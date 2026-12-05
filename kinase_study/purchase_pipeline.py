"""Outcome-blind selection, committed purchases, and separate prediction and grading."""

import json
import subprocess
import sys
from decimal import Decimal
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from .calibrate import pair_probability
from .covariance import Prior, condition, display_order
from .primary_policies import Action, POLICIES, rank_credit, rehearsal_cases
from .secondary_policies import BUNDLES, allocate, hidden_design, selection
from .storage import save_json, stage


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("ascii")


def checksum(value):
    return sha256(canonical(value)).hexdigest()


def cell(row):
    return [row["panel"], row["source"], row["variant_cell"]]


def site_plan(case, targets, menus, action):
    rows = case.rows
    indexes = list(dict.fromkeys([*targets, *action.cells]))
    return {
        "target_compounds": [case.ids[i] for i in targets],
        "target_cells": [cell(rows[i]) for i in targets],
        "eligible": [cell(rows[i]) for panel in ("A", "B") for i in menus[panel]],
        "screen": action.screen,
        "purchases": [cell(rows[i]) for i in action.cells],
        "expected_credit": action.utility,
        "prior": {
            "means": case.model.mean[indexes].tolist(),
            "latent": case.model.latent[np.ix_(indexes, indexes)].tolist(),
            "noise": case.model.noise[indexes].tolist(),
            "queries": [indexes.index(i) for i in action.cells],
        },
    }


def declaration(inputs, policies):
    return {
        "version": 1,
        "scope": "fixture" if inputs.get("fixture") else "development",
        "input_sha256": checksum(inputs["rows"]),
        "model_sha256": checksum({k: v for k, v in inputs.items() if k != "rows"}),
        "policies": policies,
    }


def masked_selection(inputs):
    if inputs.get("fixture"):
        return fixture_selection(inputs)
    cases = rehearsal_cases(inputs)
    policies, primary_actions, priors = {}, {p: {} for p in POLICIES}, {}
    for site, case in cases.items():
        for name, (targets, menus) in (
            ("main", (case.targets, case.menus)),
            ("hidden", hidden_design(case)),
        ):
            actions, prior, *_ = selection(case, targets, menus)
            for policy in (*POLICIES, "best_mixed", "gated_with_mixed"):
                policies.setdefault(f"{name}/{policy}", {"sites": {}})["sites"][site] = site_plan(
                    case, targets, menus, actions[policy]
                )
            if name == "main":
                for policy in POLICIES:
                    primary_actions[policy][site] = actions[policy]
                priors[site] = prior
                policies.setdefault("main/zero_fitted", {"sites": {}})["sites"][site] = site_plan(
                    case, targets, menus, Action("none", (), prior)
                )
    for restrict in (False, True):
        for selection_rule, action_rule in product(POLICIES, repeat=2):
            funded = allocate(cases, primary_actions[selection_rule], priors, unique_genes=restrict)
            if len(funded) != BUNDLES:
                raise ValueError("Development batch requires three funded sites")
            tag = "one_per_gene" if restrict else "unrestricted"
            sites = {}
            for site, case in cases.items():
                action = primary_actions[action_rule][site] if site in funded else Action("none", (), priors[site])
                sites[site] = site_plan(case, case.targets, case.menus, action)
            policies[f"batch/{tag}/{selection_rule}/{action_rule}"] = {"sites": sites, "budget": 2 * BUNDLES}
    for policy, plan in policies.items():
        if "budget" not in plan:
            plan["budget"] = 0 if policy == "main/zero_fitted" else 2 * len(cases)
    return declaration(inputs, policies)


def inspect_plan(commitment, expected, policy):
    if checksum(commitment) != expected or commitment["scope"] not in ("fixture", "development"):
        raise ValueError("Unrecognized purchase commitment")
    plan = commitment["policies"][policy]
    purchased = []
    for spec in plan["sites"].values():
        queries = [tuple(key) for key in spec["purchases"]]
        screens = "".join(sorted({key[0] for key in queries})) or "none"
        if (
            len(queries) != (0 if screens == "none" else 2)
            or len(set(queries)) != len(queries)
            or screens != spec["screen"]
            or not set(queries) <= set(map(tuple, spec["eligible"]))
        ):
            raise ValueError("Ineligible or malformed purchase")
        purchased.extend(queries)
    if len(purchased) != plan["budget"] or len(set(purchased)) != len(purchased):
        raise ValueError("Invalid policy budget or duplicate archived purchase")
    return plan, purchased


def broker(commitment, expected, policy, requested, read):
    """Request the exact committed cells. Only this stage gets a purchase reader."""
    _, ordered = inspect_plan(commitment, expected, policy)
    if list(map(tuple, requested)) != ordered:
        raise ValueError("Requested cells do not match the purchase commitment")
    readings = []
    for key in ordered:
        value = read(key)
        readings.append({"cell": list(key), "strength": None if value is None else str(value)})
    return {"commitment_sha256": expected, "policy": policy, "readings": readings}


def prediction_input(commitment, expected, receipt):
    policy = receipt["policy"]
    plan, purchased = inspect_plan(commitment, expected, policy)
    if receipt["commitment_sha256"] != expected or [tuple(r["cell"]) for r in receipt["readings"]] != purchased:
        raise ValueError("Receipt does not match the policy commitment")
    values = {tuple(r["cell"]): r["strength"] for r in receipt["readings"]}
    return {
        "policy": policy,
        "commitment_sha256": expected,
        "sites": {
            site: {
                "target_compounds": spec["target_compounds"],
                "target_cells": spec["target_cells"],
                "prior": spec["prior"],
                "readings": [values[tuple(key)] for key in spec["purchases"]],
            }
            for site, spec in plan["sites"].items()
        },
    }


def predict(payload):
    scores = {}
    for site, spec in payload["sites"].items():
        prior = spec["prior"]
        model = Prior(*(np.asarray(prior[k], dtype=float) for k in ("means", "latent", "noise")))
        targets = spec["target_compounds"]
        readings = [None if strength is None else float(Decimal(strength)) for strength in spec["readings"]]
        means, cov = condition(model, np.arange(len(targets)), prior["queries"], readings)
        pairs = [
            [targets[i], targets[j], pair_probability(means[i] - means[j], cov[i, i] + cov[j, j] - 2 * cov[i, j])]
            for i, j in combinations(range(len(targets)), 2)
        ]
        groups = {}
        for i in display_order(means, targets):
            groups.setdefault(float(means[i]), []).append(targets[i])
        scores[site] = {
            "target_cells": spec["target_cells"],
            "means": means.tolist(),
            "rank_groups": list(groups.values()),
            "pair_probabilities": pairs,
        }
    return {k: payload[k] for k in ("policy", "commitment_sha256")} | {"sites": scores}


def score(payload):
    frozen = payload["prediction"]
    if checksum(frozen) != payload["prediction_sha256"]:
        raise ValueError("Prediction changed after freeze")
    if frozen["sites"].keys() != payload["targets"].keys():
        raise ValueError("Grading roster differs from prediction")
    credits = {}
    for site, prediction in frozen["sites"].items():
        records = payload["targets"][site]
        if [r["cell"] for r in records] != prediction["target_cells"]:
            raise ValueError("Scorer received different target cells")
        credits[site] = rank_credit(prediction["means"], [Decimal(r["strength"]) for r in records])
    return credits


def worker(operation, payload):
    """Send only stage inputs through stdin, with all Python file opens denied in the worker."""
    result = subprocess.run(
        [sys.executable, "-B", "-m", __name__, operation],
        input=canonical(payload),
        stdout=subprocess.PIPE,
        check=True,
        cwd=Path(__file__).resolve().parents[1],
    )
    return json.loads(result.stdout)


def _no_file_access(event, _args):
    if event in {"open", "os.listdir", "os.scandir", "os.chdir", "subprocess.Popen", "os.system"} or event.startswith("socket."):
        raise PermissionError(f"Restricted pipeline worker attempted {event}")


def run_worker(operation, payload):
    if operation == "select":
        return masked_selection(payload)
    if operation == "isolation_check":
        denied = []
        for kind, path in payload.items():
            try:
                Path(path).open("rb").close()
            except PermissionError:
                denied.append(kind)
        return denied
    function = {"predict": predict, "score": score}[operation]
    return {key: function(item) for key, item in payload.items()}


def fixture_rows():
    return [
        {"panel": "A" if i == 0 else "B", "source": "synthetic", "variant_cell": f"V{i}", "compound": f"C{i}"}
        for i in range(7)
    ]


def fixture_selection(inputs):
    rows = inputs["rows"]
    case = SimpleNamespace(rows=rows, ids=[r["compound"] for r in rows], model=Prior(
        np.arange(7, dtype=float), np.eye(7), np.zeros(7)
    ))
    menus = {"A": [0], "B": list(range(1, 7))}
    policies = {}
    for name, action in (("mixed", Action("AB", (0, 1), 0)), ("zero", Action("none", (), 0))):
        policies[name] = {"sites": {"synthetic": site_plan(case, list(range(1, 7)), menus, action)},
                          "budget": len(action.cells)}
    return declaration(inputs, policies)


def grading_input(prediction, frozen_sha, read):
    if checksum(prediction) != frozen_sha:
        raise ValueError("Invalid frozen prediction")
    grading = {
        site: [{"cell": key, "strength": str(read(tuple(key)))} for key in spec["target_cells"]]
        for site, spec in prediction["sites"].items()
    }
    return {"prediction": prediction, "prediction_sha256": frozen_sha, "targets": grading}


def run(root):
    rows = fixture_rows()
    commitment = worker("select", {"fixture": True, "rows": rows})
    expected = checksum(commitment)
    store = {tuple(cell(row)): (10 if i == 1 else i) for i, row in enumerate(rows) if i}
    receipts = {}
    for policy, plan in commitment["policies"].items():
        purchases = plan["sites"]["synthetic"]["purchases"]
        receipts[policy] = broker(commitment, expected, policy, purchases, store.get)
    predictions = worker("predict", {p: prediction_input(commitment, expected, r) for p, r in receipts.items()})
    frozen = {p: checksum(v) for p, v in predictions.items()}
    scores = worker("score", {p: grading_input(v, frozen[p], store.__getitem__) for p, v in predictions.items()})
    if scores != {"mixed": {"synthetic": 15.0}, "zero": {"synthetic": 10.0}}:
        raise AssertionError("Synthetic credit differs from the known answer")
    report = {
        "scope": "known-answer fixture", "commitment_sha256": expected, "prediction_sha256": frozen,
        "scores": scores, "budget": {p: len(r["readings"]) for p, r in receipts.items()},
        "missing": {p: sum(v["strength"] is None for v in r["readings"]) for p, r in receipts.items()},
    }
    with stage(root, "purchase_pipeline", purpose="synthetic separation of purchase and scoring") as (folder, _, counts):
        counts.update(policies=len(receipts))
        save_json(folder / "summary.json", report)
    return report


if __name__ == "__main__":
    sys.addaudithook(_no_file_access)
    request = json.loads(sys.stdin.buffer.read())
    sys.stdout.buffer.write(canonical(run_worker(sys.argv[1], request)))
