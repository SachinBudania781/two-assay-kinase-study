"""Replay only chosen purchases, freeze predictions, then open and cross-check targets."""

import argparse
import json
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from statistics import mean
from time import perf_counter

from kinase_study.locked_analysis import direction
from kinase_study.purchase_pipeline import cell, checksum
from kinase_study.storage import save_json
from kinase_study.test_grade import as_decimal, native_responses, reconcile
from kinase_study.test_report import diagnostics
from kinase_study.test_reveal import load_commitment, load_gzip, predict_site, release

from .encode import FOLDER, resources
from .plan import INVENTORY, dump


def checked_plans(scratch):
    plans = load_gzip(scratch / "plans.json.gz")
    if checksum(plans) != json.loads((FOLDER / "fit-audit.json").read_text())["plans_sha256"]:
        raise ValueError("Exploratory action plans changed")
    return plans


def predict(root, masked_path, scratch):
    start = perf_counter()
    masked, _ = load_commitment(masked_path, INVENTORY / "test-action-commitment.json.gz")
    plans = checked_plans(scratch)
    allowed = set()
    keys = set()
    for name, sites in plans.items():
        if set(sites) != set(masked["sites"]):
            raise ValueError(f"Unexpected sites in {name}")
        for s, plan in sites.items():
            spec = masked["sites"][s]
            eligible = {tuple(cell(r)) for r in spec["rows"]}
            selected = {tuple(c) for c in plan["purchases"]}
            if (
                len(selected) != 2
                or len(plan["purchases"]) != 2
                or not selected <= eligible
                or {c[0] for c in selected} != {plan["screen"]}
                or plan["target_cells"] != [cell(spec["rows"][i]) for i in spec["targets"]]
            ):
                raise ValueError("Purchase or target outside design")
            keys.update(selected)
            allowed.update(eligible)
    values = release(root, keys, allowed)
    if any(v is None for v in values.values()):
        raise ValueError("Missing planned purchase")
    records = {}
    for name, sites in plans.items():
        records[name] = {}
        for s, plan in sites.items():
            readings = [{"cell": c, "strength": values[tuple(c)]} for c in plan["purchases"]]
            records[name][s] = predict_site(s, plan, readings)
    dump(scratch / "predictions.json.gz", records)
    save_json(
        FOLDER / "prediction-freeze.json",
        dict(
            plans_sha256=checksum(plans),
            predictions_sha256=checksum(records),
            policies=len(records),
            purchased_coordinates=len(keys),
        ),
    )
    save_json(FOLDER / "prediction-resources.json", resources(start))


def describe(values):
    return dict(n=len(values), mean=mean(values) if values else None)


def extra_strata(sites, specs, plans, truth):
    bins = [[] for _ in range(5)]
    coverage = defaultdict(list)
    for s, pred in sites.items():
        spec = specs[s]
        targets = [spec["rows"][i] for i in spec["targets"]]
        bought = set(map(tuple, plans[s]["purchases"]))
        for (i, j), (first, second, prob) in zip(
            combinations(range(len(targets)), 2), pred["pair_probabilities"], strict=True
        ):
            a, b = targets[i], targets[j]
            ca, cb = tuple(cell(a)), tuple(cell(b))
            if (first, second) != (a["compound"], b["compound"]):
                raise ValueError("Probability order mismatch")
            if ca in bought or cb in bought:
                continue
            actual = direction(truth[ca], truth[cb])
            bins[min(4, int(prob * 5))].append((prob, actual))
            coverage[int(bool(a["weighted"])) + int(bool(b["weighted"]))].append(
                (
                    (prob - actual) ** 2,
                    0.5 + (actual - 0.5) * (2 * direction(pred["means"][i], pred["means"][j]) - 1),
                )
            )
    return dict(
        hidden_calibration=[
            dict(
                lower=i / 5,
                upper=(i + 1) / 5,
                n=len(v),
                predicted=mean(x for x, y in v) if v else None,
                observed=mean(y for x, y in v) if v else None,
            )
            for i, v in enumerate(bins)
        ],
        hidden_pairs_by_targets_with_contact={
            str(i): dict(
                n=len(coverage[i]),
                brier=mean(x for x, y in coverage[i]) if coverage[i] else None,
                mean_pair_credit=mean(y for x, y in coverage[i]) if coverage[i] else None,
            )
            for i in range(3)
        },
    )


def grade(root, masked_path, scratch):
    start = perf_counter()
    masked, _ = load_commitment(masked_path, INVENTORY / "test-action-commitment.json.gz")
    plans = checked_plans(scratch)
    preds = load_gzip(scratch / "predictions.json.gz")
    freeze = json.loads((FOLDER / "prediction-freeze.json").read_text())
    if freeze["predictions_sha256"] != checksum(preds) or freeze["plans_sha256"] != checksum(plans):
        raise ValueError("Predictions or purchases changed after freeze")
    specs = masked["sites"]
    keys = {tuple(cell(s["rows"][i])) for s in specs.values() for i in s["targets"]}
    truth = {k: as_decimal(v) for k, v in release(root, keys, keys).items()}
    native = {k: as_decimal(v) for k, v in native_responses(root, keys).items()}
    if truth != native or None in truth.values():
        raise ValueError("Vault and native target rows differ or contain missing responses")
    results = {}
    for name, sites in preds.items():
        site_credits = {}
        receipts = {}
        purchases = {}
        for s, pred in sites.items():
            plan = plans[name][s]
            t = list(map(tuple, pred["target_cells"]))
            credit, _, missing = reconcile(
                pred["means"],
                pred["rank_groups"],
                plan["target_compounds"],
                [truth[c] for c in t],
                [native[c] for c in t],
            )
            if missing:
                raise ValueError("Incomplete site grade")
            site_credits[s] = credit
            # All purchased responses were present in the prediction stage; diagnostics only use presence.
            receipts[s] = [dict(cell=c, strength="present") for c in plan["purchases"]]
            purchases[s] = plan["purchases"]
        ds = diagnostics(masked, sites, receipts, truth)
        fixed = plans["registered_replay"]
        same = sum(
            set(map(tuple, purchases[s])) == set(map(tuple, fixed[s]["purchases"])) for s in sites
        )
        results[name] = dict(
            mean_credit=mean(site_credits.values()),
            total_credit=sum(site_credits.values()),
            per_site_credit=site_credits,
            hidden_brier=ds["hidden_brier"],
            credit_by_number_bought=ds["credit_by_number_bought"],
            purchases=purchases,
            same_purchases_as_registered_b=same,
            **extra_strata(sites, specs, plans[name], truth),
        )
        assert sum(v["n"] for v in results[name]["hidden_calibration"]) == ds["hidden_brier"]["n"]
    published = json.loads((INVENTORY / "test-sensitivities-summary.json").read_text())["ablations"]
    references = {}
    for branch in ("wt", "chemistry", "contact", "chemistry_rank", "main", "scaffold_held_out"):
        policies = published[branch]["policies"]
        references[branch] = {}
        for label, policy in (
            ("fixed_b", "optimized_b" if branch == "main" else "fixed_optimized_b"),
            ("own_b", "optimized_b"),
            ("own_a", "best_a"),
            ("gated", "gated_a_or_b"),
        ):
            item = policies[f"{branch}/{policy}"]
            references[branch][label] = {
                k: item[k] for k in ("mean_credit", "total_credit", "hidden_brier")
            }
    replay = results["registered_replay"]
    expected = references["main"]["own_b"]
    if (
        replay["total_credit"] != expected["total_credit"]
        or replay["hidden_brier"]["n"] != expected["hidden_brier"]["n"]
        or abs(replay["hidden_brier"]["mean"] - expected["hidden_brier"]["mean"]) > 1e-12
    ):
        raise ValueError("Failed to reproduce the registered comparator")
    save_json(
        FOLDER / "results.json",
        dict(
            scope="post-results exploration",
            native_targets_verified=len(keys),
            registered_references=references,
            replay=results,
        ),
    )
    save_json(FOLDER / "grading-resources.json", resources(start))
    for k in (
        "registered_replay",
        "esm/fixed_optimized_b",
        "esm/optimized_b",
        "esm/best_a",
        "esm/gated",
    ):
        r = results[k]
        print(k, r["mean_credit"], r["hidden_brier"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("predict", "grade"))
    for arg in ("data", "masked", "scratch"):
        parser.add_argument(arg, type=Path)
    a = parser.parse_args()
    (predict if a.stage == "predict" else grade)(a.data, a.masked, a.scratch)
