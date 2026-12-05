"""Verify the test action commitment using the registered masked inputs alone."""

import argparse
import gzip
import hashlib
import json
import math
from itertools import combinations, product
from pathlib import Path

import numpy as np

from .locked_choices import make_case
from .verify_acquisition import reference_credit


REGISTERED_INPUT_SHA256 = "1172ff49b4643fe5a89d096dc341c650fe54a6032472dbc709ec85b2e8c4d053"


def digest(value):
    data = json.dumps(value, separators=(",", ":"), sort_keys=True, allow_nan=False)
    return hashlib.sha256(data.encode("ascii")).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def close(actual, expected, label):
    require(math.isclose(actual, expected, rel_tol=0, abs_tol=1e-9), label)


def address(row):
    return row["panel"], row["source"], row["variant_cell"]


def credit(model, targets, probes):
    """Dense covariance solve and conditional-normal quadrature for a fixed pair."""
    indices = list(dict.fromkeys([*targets, *probes]))
    mean = model.mean[indices]
    cov = model.latent[np.ix_(indices, indices)] + np.diag(model.noise[indices])
    q = [indices.index(i) for i in probes]
    t = list(range(len(targets)))
    if q:
        block = cov[np.ix_(q, q)]
        weights = np.linalg.solve(block, cov[np.ix_(q, t)])
        chol = np.linalg.cholesky(block)
    total = 0.0
    for i, j in combinations(t, 2):
        if i in q and j in q:
            total += 1
            continue
        residual = np.zeros(len(indices))
        residual[i], residual[j] = 1, -1
        signal = 0.0
        if q:
            w = weights[:, i] - weights[:, j]
            residual[q] -= w
            signal = np.linalg.norm(chol.T @ w)
        total += reference_credit(mean[i] - mean[j], signal, math.sqrt(residual @ cov @ residual))
    return total


def check_hashes(inputs, output):
    names = output["policies"].keys()
    sites = inputs["sites"]
    require(names == output["hashes"].keys() and len(names) == 91, "Policy roster")
    model_digest = digest({k: v for k, v in inputs.items() if k != "sites"})
    site_digests = {s: digest(v) for s, v in sites.items()}
    prior_keys = {"prior", "prior_means", "prior_activity", "prior_ref", "full_prior_input"}
    coordinates = {s: {address(r) for r in v["rows"]} for s, v in sites.items()}
    for name, plans in output["policies"].items():
        require(plans.keys() == sites.keys(), f"{name} site roster")
        manifest = {
            s: dict(
                policy=name, masked_site_sha256=site_digests[s], model_bundle_sha256=model_digest
            )
            for s in sites
        }
        priors = {s: {k: v for k, v in row.items() if k in prior_keys} for s, row in plans.items()}
        expected = dict(
            input_manifest=manifest,
            actions_sha256=digest(plans),
            inputs_sha256=digest(manifest),
            priors_sha256=digest(priors),
        )
        require(expected == output["hashes"][name], f"{name} hashes")
        funded = set()
        for s, row in plans.items():
            if name.startswith("uniform/"):
                screen = name.split("/")[1]
                expected_menu = sorted(
                    (r for r in sites[s]["rows"] if r["panel"] == screen),
                    key=lambda r: r["compound"],
                )
                require(
                    list(map(tuple, row["cells"])) == list(map(address, expected_menu))
                    and row["budget_per_realization"] == 2
                    and row["denominator"] == math.comb(len(expected_menu), 2),
                    f"{s} {name} support",
                )
                continue
            q = list(map(tuple, row["purchases"]))
            count = len(q)
            if name.startswith(("cost/", "batch/")):
                allowed = (0, 2)
            else:
                allowed = (0,) if name.startswith("zero_") else (2,)
            eligible = set(map(tuple, row["eligible"])) if "eligible" in row else coordinates[s]
            require(
                count in allowed and len(set(q)) == count and set(q) <= eligible <= coordinates[s],
                f"{s} {name} purchases",
            )
            if q:
                funded.add(s)
        if name.startswith("batch/"):
            require(len(funded) == 3, f"{name} batch size")
            if name.startswith("batch/1/"):
                require(
                    len({sites[s]["rows"][0]["gene"] for s in funded}) == 3,
                    f"{name} distinct genes",
                )
        if name.startswith("cost/"):
            ledger = output["cost_ledger"][name]
            _, rule, price, setup = name.split("/")
            remaining, paid = 2 * len(sites), set()
            require(
                len(ledger) == len(funded) and {x["site"] for x in ledger} == funded,
                f"{name} sites",
            )
            for entry in ledger:
                s = entry["site"]
                rows = {address(r): r for r in sites[s]["rows"]}
                cells = plans[s]["purchases"]
                require(
                    cells == output["policies"]["main/" + rule][s]["purchases"],
                    f"{name} fixed actions",
                )
                compounds = {(p[0], rows[tuple(p)]["compound"]) for p in cells}
                charged = sum(float(price[1:]) if p == "A" else 1 for p, _ in compounds)
                charged += float(setup[5:]) * len(compounds - paid)
                remaining -= charged
                paid.update(compounds)
                require(
                    entry["charged"] == charged and entry["remaining"] == remaining >= 0,
                    f"{name} costs",
                )


def check_choices(site, spec, case, output, tag):
    rows = spec["rows"]
    mapping = {address(r): i for i, r in enumerate(rows)}
    plans = {
        k: output["policies"][tag + "/" + k][site]
        for k in ("best_a", "optimized_b", "best_mixed", "gated_a_or_b", "gated_with_mixed")
    }
    targets = spec["targets"]
    if tag == "hidden":

        def hidden_key(i):
            r = rows[i]
            v = f"{r['ref']}{r['position']}{r['alt']}"
            return digest([r["gene"], v, r["compound"], "common-hidden-1"]), r["compound"]

        targets = sorted(targets, key=hidden_key)[:4]
    forbidden = {rows[i]["compound"] for i in targets} if tag == "hidden" else set()
    parents = {rows[i]["ligand_key"].split("-")[0] for i in targets} if tag == "hidden" else set()
    menus = {
        p: sorted(
            (
                r["compound"]
                for r in rows
                if r["panel"] == p
                and r["compound"] not in forbidden
                and r["ligand_key"].split("-")[0] not in parents
            )
        )
        for p in ("A", "B")
    }
    q = {}
    evidence = output["gate"][tag][site]
    base = credit(case.model, targets, [])
    close(evidence["prior"], base, f"{site} {tag} prior")
    for arm, key in (("A", "best_a"), ("B", "optimized_b"), ("AB", "best_mixed")):
        plan = plans[key]
        require(
            list(map(tuple, plan["target_cells"])) == [address(rows[i]) for i in targets], "Targets"
        )
        require(plan["screen"] == arm, "Selected screen")
        q[arm] = [mapping[tuple(cell)] for cell in plan["purchases"]]
        prior_indices = list(dict.fromkeys([*targets, *q[arm]]))
        prior = plan["prior"]
        require(prior["queries"] == [prior_indices.index(i) for i in q[arm]], "Prior query indices")
        require(
            np.array_equal(prior["means"], case.model.mean[prior_indices]), "Committed prior means"
        )
        require(
            np.array_equal(prior["noise"], case.model.noise[prior_indices]), "Committed prior noise"
        )
        require(
            np.array_equal(
                prior["latent"], case.model.latent[np.ix_(prior_indices, prior_indices)]
            ),
            "Committed prior covariance",
        )
        recorded = output["full_utilities"][site][tag + "/" + arm]
        require(recorded["menu_ids"] == menus, "Search menu")
        pairs = product(menus["A"], menus["B"]) if arm == "AB" else combinations(menus[arm], 2)
        size = len(menus["A"]) * len(menus["B"]) if arm == "AB" else math.comb(len(menus[arm]), 2)
        scores = recorded["credits"]
        require(len(scores) == size and all(map(math.isfinite, scores)), "Search coverage")
        best = max(scores)
        ids, value = next((ids, v) for ids, v in zip(pairs, scores) if best - v <= 1e-8)
        require(ids == tuple(rows[i]["compound"] for i in q[arm]), f"{site} {tag} {arm} tie rule")
        close(value, plan["expected_credit"], "Winner utility")
        close(value, credit(case.model, targets, q[arm]), "Independent winner utility")
    for arm, field in (("A", "refit_A_minus_B"), ("AB", "refit_AB_minus_B")):
        gaps = evidence[field]
        require(gaps.keys() == case.refits.keys() and len(gaps) == 10, "Refit roster")
        for gene, model in case.refits.items():
            close(
                gaps[gene],
                credit(model, targets, q[arm]) - credit(model, targets, q["B"]),
                "Refit difference",
            )
    b, a, ab = (plans[k] for k in ("optimized_b", "best_a", "best_mixed"))
    gap = a["expected_credit"] - b["expected_credit"]
    a_pass = gap > 0.5 and min(evidence["refit_A_minus_B"].values()) > 0
    ab_pass = (
        ab["expected_credit"] - b["expected_credit"] > 0.5
        and min(evidence["refit_AB_minus_B"].values()) > 0
    )
    chosen = a if a_pass else b
    reason = "passes_gate" if a_pass else "nonpositive_refit"
    if gap <= 0.5:
        reason = "gain_does_not_exceed_margin"
    require(reason == evidence["reason"], "Gate reason")
    extended = chosen
    if ab_pass and (not a_pass or ab["expected_credit"] - a["expected_credit"] > 1e-8):
        extended = ab
    require(
        chosen == plans["gated_a_or_b"] and extended == plans["gated_with_mixed"], "Gate decision"
    )
    if tag == "main":
        report = output["pre_reveal"]["sites"][site]
        for k, value in dict(
            U0=base,
            U_A=a["expected_credit"],
            U_B=b["expected_credit"],
            A_minus_B=gap,
            expected_gated_gain=chosen["expected_credit"] - b["expected_credit"],
            perfect_information_ceiling=15 - b["expected_credit"],
        ).items():
            close(report[k], value, k)
        require(report["screen"] == chosen["screen"], "Primary screen")


def verify(inputs, record):
    require(
        digest(inputs) == record["input_sha256"] == REGISTERED_INPUT_SHA256, "Registered input hash"
    )
    check_hashes(inputs, record)
    for site, spec in inputs["sites"].items():
        case = make_case(spec, inputs["primary"], "full")
        for tag in ("main", "hidden"):
            check_choices(site, spec, case, record, tag)
    stats = record["pre_reveal"]
    require(stats["sites"].keys() == inputs["sites"].keys(), "Primary site roster")
    n = len(stats["sites"])
    g = sum(s["screen"] == "A" for s in stats["sites"].values())
    over = sum(s["A_minus_B"] > 0.5 for s in stats["sites"].values())
    require(n == stats["N"] == 11 and g == stats["g"], "Primary count")
    close(stats["fraction_selecting_A"], g / n, "Switch fraction")
    close(stats["fraction_over_main_margin"], over / n, "Margin fraction")
    close(stats["model_free_primary_ceiling"], 15 * g / n, "Primary ceiling")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("commitment", type=Path)
    args = parser.parse_args()
    with gzip.open(args.inputs) as source, gzip.open(args.commitment) as result:
        verify(json.load(source), json.load(result))
    print(
        "Verified 91 policies, 11 sites, primary and hidden pair choices, refits and the primary ceiling."
    )
