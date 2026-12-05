"""Score prespecified contact, ablation, compound and cost sensitivities."""

import argparse
import json
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from statistics import mean

from .contact_mechanism import build_matches, report_mechanism
from .cost_replay import report_economics
from .locked_analysis import direction, panel_inference
from .purchase_pipeline import cell, checksum
from .storage import digest
from .test_grade import as_decimal, grade, verify_freeze
from .test_report import diagnostics, paired_rows, summarize_scores
from .test_reveal import load_commitment, load_gzip

BRANCHES = (
    "main",
    "wt",
    "rank",
    "chemistry",
    "contact",
    "chemistry_rank",
    "shuffle",
    "gene_disjoint",
    "catalog",
    "scaffold_held_out",
)
CORE = ("optimized_b", "gated_a_or_b", "best_a")
HIDDEN_FORCED_A = "hidden/best_a"


def policy_names(locked):
    return {k for k in locked["policies"] if k.split("/")[0] in (*BRANCHES, "hidden", "cost")} | {
        "zero_fitted"
    }


def pair_inference(masked, fixed, a, b, truth, band=0):
    return panel_inference(paired_rows(masked, fixed[b], fixed[a], truth, band=band))


def ablations(masked, locked, fixed, receipts, truth, scores):
    result = {}
    for branch in BRANCHES:
        independently = {verb: f"{branch}/{verb}" for verb in CORE}
        reference = independently["optimized_b"]
        fixed_actions = {
            verb: f"{branch}/fixed_{verb}" if branch != "main" else f"main/{verb}"
            for verb in CORE[:2]
        }
        for name, policy in fixed_actions.items():
            # Different target lists (catalog) are valid. The purchased cells have to stay the same.
            for site, action in locked["policies"][policy].items():
                if action["purchases"] != locked["policies"][f"main/{name}"][site]["purchases"]:
                    raise ValueError(f"{policy}/{site} changed a fixed purchase")
        names = set(independently.values()) | set(fixed_actions.values())
        records = {}
        for p in sorted(names):
            ds = diagnostics(masked, fixed[p], receipts[p], truth)
            records[p] = scores[p] | {
                k: ds[k]
                for k in (
                    "hidden_brier",
                    "hidden_non_tie_brier",
                    "calibration",
                    "credit_by_number_bought",
                    "top_choice_regret",
                    "reversal_recall",
                    "false_reversal",
                )
            }
        results = dict(
            policies=records,
            same_purchases=fixed_actions,
            independently_optimized=independently,
            independently_optimized_a_switches=sum(
                row["screen"] == "A"
                for row in locked["policies"][independently["gated_a_or_b"]].values()
            ),
            independently_optimized_gated_vs_b=pair_inference(
                masked, fixed, independently["gated_a_or_b"], reference, truth
            ),
            independently_optimized_forced_a_vs_b=pair_inference(
                masked, fixed, independently["best_a"], reference, truth
            ),
            fixed_gated_vs_fixed_b=pair_inference(
                masked, fixed, fixed_actions["gated_a_or_b"], fixed_actions["optimized_b"], truth
            ),
        )
        if branch != "catalog":
            results["fixed_b_vs_full_using_identical_purchases"] = pair_inference(
                masked, fixed, fixed_actions["optimized_b"], "main/optimized_b", truth
            )
        result[branch] = results
    return result


def shuffle_audit(masked, fixed):
    bins = defaultdict(list)
    for spec in masked["sites"].values():
        for r in spec["rows"]:
            if bool(r["weighted"]) != bool(r["shuffled_weighted"]):
                raise ValueError("A shuffle changed contact missingness")
            if r["weighted"]:
                bins[r["gene"], r["panel"], min(3, int(4 * r["rank"]))].append(r)
    for group in bins.values():
        if Counter(r["weighted"] for r in group) != Counter(r["shuffled_weighted"] for r in group):
            raise ValueError("The frozen shuffle moved profiles between strata")
    return dict(
        observed_profiles=sum(map(len, bins.values())),
        changed_profiles=sum(
            r["weighted"] != r["shuffled_weighted"] for group in bins.values() for r in group
        ),
        identical_main_predictions={p: fixed["main/" + p] == fixed["shuffle/" + p] for p in CORE},
    )


def geometric_coverage(masked, index_key):
    summaries = {}
    for site, spec in masked["sites"].items():
        rows = spec["rows"]
        targets = spec[index_key]
        source = [i for i, row in enumerate(rows) if row["panel"] == "A"]
        details = []
        for i in targets:
            r = rows[i]
            nearest = max(spec["branches"][0][i][j] for j in source)
            shared = bool(
                r["scaffold"] and any(rows[j]["scaffold"] == r["scaffold"] for j in source)
            )
            details.append(
                dict(
                    compound=r["compound"],
                    connectivity=r["ligand_key"].split("-")[0],
                    scaffold=r["scaffold"] or None,
                    direct_annotated=r["direct"] is not None,
                    profile_observed=bool(r["weighted"]),
                    nearest_source_tanimoto=nearest,
                    exact_source_scaffold=shared,
                )
            )
        wts = [rows[i]["wt"] for i in targets]
        summaries[site] = dict(
            targets=details,
            wt_span=max(wts) - min(wts),
            exact_wt_endpoint_zero=wts.count(0),
            exact_wt_endpoint_hundred=wts.count(100),
        )
    targets = [row for spec in summaries.values() for row in spec["targets"]]
    scaffold_frequencies = Counter(r["scaffold"] for r in targets if r["scaffold"])
    return dict(
        sites=len(summaries),
        target_slots=len(targets),
        unique_target_parents=len({r["connectivity"] for r in targets}),
        unique_menus=len(
            {
                tuple(sorted(r["connectivity"] for r in spec["targets"]))
                for spec in summaries.values()
            }
        ),
        scaffold_groups=len(scaffold_frequencies),
        unassigned_scaffold_slots=sum(not r["scaffold"] for r in targets),
        exact_purchasable_source_scaffold_slots=sum(r["exact_source_scaffold"] for r in targets),
        mean_nearest_purchasable_source_tanimoto=mean(
            r["nearest_source_tanimoto"] for r in targets
        ),
        min_nearest_purchasable_source_tanimoto=min(r["nearest_source_tanimoto"] for r in targets),
        max_nearest_purchasable_source_tanimoto=max(r["nearest_source_tanimoto"] for r in targets),
        missing_direct_contact_slots=sum(not r["direct_annotated"] for r in targets),
        missing_contact_profile_slots=sum(not r["profile_observed"] for r in targets),
        per_site=summaries,
    )


def pair_credit(pred, actual):
    return 0.5 + (pred - 0.5) * (2 * actual - 1)


def missing_contact_strata(masked, fixed, truth):
    strata = {
        (field, count): []
        for field in ("missing_direct_annotations", "missing_contact_profiles")
        for count in range(3)
    }
    for s, b in fixed["main/optimized_b"].items():
        a = fixed["main/gated_a_or_b"][s]
        x = fixed["main/best_a"][s]
        if a["target_cells"] != b["target_cells"] or x["target_cells"] != b["target_cells"]:
            raise ValueError("Primary contact stratum targets differ")
        rows = {tuple(cell(r)): r for r in masked["sites"][s]["rows"]}
        for i, j in combinations(range(len(b["target_cells"])), 2):
            coords = [tuple(b["target_cells"][u]) for u in (i, j)]
            ds = [direction(p["means"][i], p["means"][j]) for p in (b, a, x)]
            observed = [truth[c] for c in coords]
            direct = sum(rows[c]["direct"] is None for c in coords)
            profile = sum(not rows[c]["weighted"] for c in coords)
            outcome = None if None in observed else direction(*observed)
            strata["missing_direct_annotations", direct].append((s, ds, outcome))
            strata["missing_contact_profiles", profile].append((s, ds, outcome))
    output = []
    for (kind, count), values in strata.items():
        known = [(ds, y) for _, ds, y in values if y is not None]
        credit = [
            mean(pair_credit(ds[i], y) for ds, y in known) if known else None for i in range(3)
        ]
        output.append(
            dict(
                stratum=kind,
                members_missing=count,
                sites=len({s for s, _, _ in values}),
                scheduled_pairs=len(values),
                available_pairs=len(known),
                optimized_b_mean_credit=credit[0],
                gated_mean_credit=credit[1],
                forced_a_mean_credit=credit[2],
                gated_minus_b_mean_credit=credit[1] - credit[0] if known else None,
                forced_a_minus_b_mean_credit=credit[2] - credit[0] if known else None,
            )
        )
    return output


def compound_sensitivities(masked, fixed, truth, coverage_path):
    main, catalog = (geometric_coverage(masked, key) for key in ("targets", "catalog"))
    replay_coverage = json.loads(coverage_path.read_bytes())["coverage"]
    for scope, derived in (("measured", main), ("catalog", catalog)):
        registered = replay_coverage[scope]["test"]
        if (
            derived["sites"] != registered["sites"]
            or derived["exact_purchasable_source_scaffold_slots"]
            != registered["exact_purchasable_scaffold_targets"]
            or abs(
                derived["mean_nearest_purchasable_source_tanimoto"]
                - registered["mean_nearest_purchasable"]
            )
            > 1e-12
        ):
            raise ValueError(
                f"{scope} source geometry does not reconcile with the masked inventory"
            )
        derived["exact_measured_source_scaffold_slots"] = registered[
            "exact_measured_scaffold_targets"
        ]
        derived["mean_nearest_measured_source_tanimoto"] = registered["mean_nearest_measured"]
    changed = {
        s: dict(
            measured_order=[v["compound"] for v in info["targets"]],
            catalog_order=[v["compound"] for v in catalog["per_site"][s]["targets"]],
        )
        for s, info in main["per_site"].items()
        if {v["connectivity"] for v in info["targets"]}
        != {v["connectivity"] for v in catalog["per_site"][s]["targets"]}
    }
    checks = {}
    for s, spec in masked["sites"].items():
        fit = masked["scaffold_models"][spec["scaffold_model"]]
        groups = sorted({r["scaffold"] for r in main["per_site"][s]["targets"] if r["scaffold"]})
        if checksum(groups) != spec["scaffold_model"] or groups != fit["excluded_scaffolds"]:
            raise ValueError(f"Wrong target scaffolds excluded from the frozen fit at {s}")
        checks[s] = dict(excluded_scaffolds=groups, refit_kinases=sorted(fit["outer_fold_models"]))
    wt_qualified = {s for s, info in main["per_site"].items() if info["wt_span"] >= 20}
    sensitivity = {}
    for a in ("main/gated_a_or_b", "main/best_a"):
        rows = paired_rows(masked, fixed["main/optimized_b"], fixed[a], truth)
        selected = [r for r in rows if r["site"] in wt_qualified]
        sensitivity[a] = dict(
            eligible_sites=len(selected),
            scheduled_pairs=15 * len(selected),
            inference=panel_inference(selected) if selected else None,
        )
    return dict(
        measured_source_exclusion=main,
        full_catalog_exclusion=catalog,
        changed_target_sets=changed,
        scaffold_held_out_checks=checks,
        distinct_scaffold_excluded_fits=len(masked["scaffold_models"]),
        wt_span_at_least_20=sensitivity,
        missing_contact_pair_strata=missing_contact_strata(masked, fixed, truth),
        direct_read_strata_source="inventory/test-results-summary.json",
    )


def summarize(inputs, actions, freeze, published, grades, coverage):
    masked, locked = load_commitment(inputs, actions)
    manifest = verify_freeze(freeze, published)
    plans = locked["policies"][HIDDEN_FORCED_A]
    matched = build_matches(masked, plans)
    fixed = load_gzip(freeze / "fixed.json.gz")
    receipts = load_gzip(freeze / "receipts.json.gz")
    results = load_gzip(grades)
    if results["freeze_sha256"] != digest(published) or results["scores"].keys() != policy_names(
        locked
    ):
        raise ValueError("Expected a reconciled grade for each frozen sensitivity policy")
    truth = {tuple(c): as_decimal(v) for c, v in results["truth_by_cell"]}
    scores = summarize_scores(results["scores"])
    return dict(
        provenance=dict(
            action_gzip_sha256=manifest["action_gzip_sha256"],
            prediction_freeze_sha256=digest(published),
            sensitivity_grades_sha256=digest(grades),
            geometry_inventory_sha256=digest(coverage),
            native_target_cells=results["independently_reconciled_target_cells"],
            scored_policies=results["scored_policies"],
        ),
        contact_mechanism=report_mechanism(matched, plans, fixed[HIDDEN_FORCED_A], truth),
        ablations=ablations(masked, locked, fixed, receipts, truth, scores),
        shuffle_audit=shuffle_audit(masked, fixed),
        compound_sensitivities=compound_sensitivities(masked, fixed, truth, coverage),
        economics=report_economics(locked, masked, fixed, results["scores"], truth),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="stage", required=True)
    grade_parser, summary_parser = sub.add_parser("grade"), sub.add_parser("summarize")
    for p in (grade_parser, summary_parser):
        for field in ("inputs", "actions", "freeze", "published"):
            p.add_argument(field, type=Path)
    grade_parser.add_argument("root", type=Path)
    summary_parser.add_argument("grades", type=Path)
    summary_parser.add_argument("coverage", type=Path)
    for p in (grade_parser, summary_parser):
        p.add_argument("output", type=Path)
    args = parser.parse_args()
    common = (args.inputs, args.actions, args.freeze, args.published)
    if args.stage == "grade":
        _, locked = load_commitment(args.inputs, args.actions)
        result = grade(args.root, *common, args.output, policies=policy_names(locked))
        print(
            f"Reconciled {result['independently_reconciled_target_cells']} target cells "
            f"for {result['scored_policies']} frozen policies."
        )
    else:
        result = summarize(*common, args.grades, args.coverage)
        with args.output.open("x", encoding="utf-8", newline="\n") as stream:
            json.dump(result, stream, sort_keys=True, indent=2, allow_nan=False)
            stream.write("\n")
        print(
            f"Matched {result['contact_mechanism']['matched_pairs']} contact pair comparisons and "
            f"verified {result['economics']['policy_replays']} committed economic replays."
        )
