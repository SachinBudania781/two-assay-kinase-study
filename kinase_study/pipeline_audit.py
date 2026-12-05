"""Instrument the committed acquisition pipeline on approved development cells."""

from decimal import Decimal
from random import Random

from .model_data import observation_key
from .primary_policies import rehearsal_inputs
from .purchase_pipeline import (
    broker, canonical, cell, checksum, grading_input, inspect_plan, prediction_input, worker,
)
from .storage import current, save_json, stage

SEED = 241227


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def read_port(store, accessed):
    def read(key):
        accessed.append(key)
        return store[key]
    return read


def predict_trial(commitment, committed_sha, portfolios, store_for, audit):
    received = {}
    for policy, choices in portfolios.items():
        accessed = []
        receipt = broker(commitment, committed_sha, policy, choices, read_port(store_for(policy), accessed))
        require(accessed == choices, f"Unexpected broker access for {policy}")
        audit[policy] = {
            "cells": accessed, "unavailable": [v["cell"] for v in receipt["readings"] if v["strength"] is None],
        }
        received[policy] = prediction_input(commitment, committed_sha, receipt)
    return worker("predict", received)


def grade(frozen, hashes, store, audit):
    requests = {}
    for policy, prediction in frozen.items():
        accessed = []
        requests[policy] = grading_input(prediction, hashes[policy], read_port(store, accessed))
        audit[policy] = accessed
    return worker("score", requests)


def same_site_predictions(left, right):
    return canonical(left["sites"]) == canonical(right["sites"])


def inspect_design(commitment, rows, baseline):
    plans = commitment["policies"]
    records = {tuple(cell(r)): r for r in rows}
    fallback = 0
    for site, gated in plans["main/gated_a_or_b"]["sites"].items():
        if gated["screen"] == "B":
            require(gated == plans["main/optimized_b"]["sites"][site], "B fallback differs")
            require(
                canonical(baseline["main/gated_a_or_b"]["sites"][site])
                == canonical(baseline["main/optimized_b"]["sites"][site]), "B fallback prediction differs",
            )
            fallback += 1
    hidden_plans = [policy for key, policy in plans.items() if key.startswith("hidden/")]
    for plan in hidden_plans:
        for spec in plan["sites"].values():
            targets = [records[tuple(key)] for key in spec["target_cells"]]
            require(len(targets) == 4, "Wrong number of hidden targets")
            barred_ids = {r["compound"] for r in targets}
            barred_parents = {r["ligand_key"].split("-")[0] for r in targets}
            for key in spec["eligible"]:
                row = records[tuple(key)]
                require(row["compound"] not in barred_ids and row["ligand_key"].split("-")[0] not in barred_parents,
                        "A hidden target or alias remained eligible")
    batches = [plan for key, plan in plans.items() if key.startswith("batch/")]
    for plan in batches:
        require(plan["budget"] == 6 and sum(bool(v["purchases"]) for v in plan["sites"].values()) == 3,
                "Batch budget is not three two-reading bundles")
    return fallback, len(hidden_plans), len(batches)


def run(root):
    inputs, responses = rehearsal_inputs(root)
    rows = inputs["rows"]
    store = {tuple(cell(row)): responses[observation_key(row)] for row in rows}
    require(len(store) == len(rows) == len(responses), "Required distinct approved cells")
    access = {name: {} for name in ("purchase", "unbought", "bought", "missing", "grading")}
    isolation = worker("isolation_check", {
        "raw": str(root / "raw" / "unused-fixture-path"),
        "vault": str(root / "scoring" / "harvard" / current(root, "harvard").name / "responses.csv"),
    })
    require(set(isolation) == {"raw", "vault"}, "Worker opened a response file")
    commitment = worker("select", inputs)
    expected = checksum(commitment)
    portfolios = {p: inspect_plan(commitment, expected, p)[1] for p in commitment["policies"]}
    baseline = predict_trial(commitment, expected, portfolios, lambda _: store, access["purchase"])
    frozen = {p: checksum(pred) for p, pred in baseline.items()}
    grades = grade(baseline, frozen, store, access["grading"])
    fallback, hidden, batches = inspect_design(commitment, rows, baseline)

    rng = Random(SEED)
    replacements = {key: value + Decimal(rng.randrange(1, 1_000_000)) / 1000 for key, value in store.items()}
    purchases = {p: set(choices) for p, choices in portfolios.items()}
    scrambled = {p: replacements | {key: store[key] for key in keys} for p, keys in purchases.items()}
    require(worker("select", inputs) == commitment, "Frozen selection did not reproduce")
    trial = predict_trial(commitment, expected, portfolios, scrambled.__getitem__, access["unbought"])
    require({p: checksum(prediction) for p, prediction in trial.items()} == frozen,
            "An unpurchased response changed a frozen prediction")

    batch_policy = "batch/unrestricted/optimized_b/optimized_b"
    altered_cell = portfolios[batch_policy][0]
    altered = store | {altered_cell: store[altered_cell] + Decimal(40)}
    trial = predict_trial(commitment, expected, portfolios, lambda _: altered, access["bought"])
    changed = 0
    for policy, plan in commitment["policies"].items():
        for site, spec in plan["sites"].items():
            before, after = baseline[policy]["sites"][site], trial[policy]["sites"][site]
            if canonical(before) != canonical(after):
                require(list(altered_cell) in spec["purchases"], "A purchased value affected an ineligible prediction")
                changed += 1
    require(changed > 0 and not same_site_predictions(baseline[batch_policy], trial[batch_policy]),
            "Purchased perturbation did not exercise the batch update")

    mixed = "main/best_mixed"
    missing_cell = next(key for key in portfolios[mixed] if key[0] == "A")
    missing = predict_trial(commitment, expected, {mixed: portfolios[mixed]}, lambda _: store | {missing_cell: None},
                            access["missing"])
    missing_sha = {mixed: checksum(missing[mixed])}
    require(len(access["missing"][mixed]["cells"]) == len(portfolios[mixed])
            and access["missing"][mixed]["unavailable"] == [list(missing_cell)], "Missing acquisition lost its charge")
    trial = predict_trial(commitment, expected, {mixed: portfolios[mixed]},
                         lambda _: altered | {missing_cell: None}, {})
    for site, spec in commitment["policies"][mixed]["sites"].items():
        if list(altered_cell) not in spec["purchases"]:
            require(canonical(trial[mixed]["sites"][site]) == canonical(missing[mixed]["sites"][site]),
                    "Missing mixed read allowed a cross-site update")
    grade(missing, missing_sha, store, access.setdefault("missing_grading", {}))

    requested = [*portfolios[mixed], next(key for key in store if key not in purchases[mixed])]
    rejected_reads = []
    try:
        broker(commitment, expected, mixed, requested, read_port(store, rejected_reads))
    except ValueError as error:
        require("do not match" in str(error) and not rejected_reads, "Forbidden request reached the store")
    else:
        raise AssertionError("Forbidden broker request was accepted")

    scope = {
        "fit_preparation": ["approved development responses", "frozen model", "masked development rows"],
        "selector": ["masked development rows", "frozen model", "development refit parameters"],
        "broker": ["commitment", "authorized purchased cells"],
        "predictor": ["site priors", "broker receipts"],
        "scorer": ["frozen predictions", "native development target cells"],
    }
    trace = {"stage_inputs": scope, "cells": access, "denied_files": isolation}
    report = {
        "status": "passed", "scope": "development rehearsal", "seed": SEED,
        "development_sites": len(baseline["main/optimized_b"]["sites"]), "development_cells": len(store),
        "policy_paths": len(portfolios), "identical_b_fallback_sites": fallback,
        "hidden_policy_paths": hidden, "six_read_batches": batches,
        "unbought_replacements_checked": sum(len(store) - len(keys) for keys in portfolios.values()),
        "changed_site_policy_predictions": changed, "forbidden_requests_rejected_before_read": 1,
        "denied_file_probes": isolation, "mixed_missing_still_charged": True,
        "commitment_sha256": expected, "predictions_sha256": checksum(frozen), "scores_sha256": checksum(grades),
        "access_trace_sha256": checksum(trace), "test_actions_generated": 0, "test_responses_decoded": 0,
    }
    with stage(root, "pipeline_audit", purpose="instrumented development-only purchase rehearsal") as (folder, vault, counts):
        save_json(folder / "summary.json", report)
        save_json(vault / "access-trace.json", trace)
        save_json(vault / "commitment.json", commitment)
        save_json(vault / "frozen-predictions.json", baseline)
        counts.update(development_sites=report["development_sites"], policy_paths=len(portfolios))
    return report
