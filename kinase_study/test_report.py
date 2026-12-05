"""Run registered fixed-panel inference and diagnostics on reconciled, frozen test scores."""

import argparse
import json
from collections import Counter
from decimal import Decimal
from itertools import combinations, product
from math import fsum
from pathlib import Path
from statistics import mean

import numpy as np

from .locked_analysis import (
    BOOTSTRAP_DRAWS,
    BOOTSTRAP_SEED,
    batch_gain,
    paired_site,
    panel_inference,
    ranking_diagnostics,
)
from .purchase_pipeline import cell
from .storage import digest
from .test_grade import as_decimal, verify_freeze
from .test_reveal import load_commitment, load_gzip

DIRECT = "main/optimized_b"
GATED = "main/gated_a_or_b"
WITHIN = ("optimized_b", "gated_a_or_b")


def paired_rows(masked, direct, gated, truth, *, band=0):
    rows = []
    for s, b in direct.items():
        a = gated[s]
        if a["target_cells"] != b["target_cells"]:
            raise ValueError("The two policies must use the same target cells")
        selected = list(map(tuple, b["target_cells"]))
        by_cell = {tuple(cell(r)): r for r in masked["sites"][s]["rows"]}
        row = by_cell[selected[0]]
        rows.append(
            dict(
                site=s,
                gene=row["gene"],
                position=int(row["position"]),
                variant=f"{row['ref']}{row['position']}{row['alt']}",
                menu=[by_cell[c]["compound"] for c in selected],
                **paired_site(a["means"], b["means"], [truth[c] for c in selected], tie_band=band),
            )
        )
    return rows


def allocation_inference(masked, locked, fixed, truth, rows):
    """Rebuild each of the eight crossed allocations inside each whole-gene draw."""
    selected = locked["pre_reveal"]["sites"]
    expected = {
        "optimized_b": {s: r["U_B"] - r["U0"] for s, r in selected.items()},
        "gated_a_or_b": {
            s: r["U_B"] + r["expected_gated_gain"] - r["U0"] for s, r in selected.items()
        },
    }
    observed = {
        a: {
            r["site"]: (r["lower"], r["upper"])
            for r in paired_rows(masked, fixed["zero_fitted"], fixed["main/" + a], truth)
        }
        for a in WITHIN
    }
    genes = sorted({r["gene"] for r in rows})
    rng = np.random.Generator(np.random.PCG64(BOOTSTRAP_SEED))
    draws = [
        tuple(genes[i] for i in row)
        for row in rng.integers(len(genes), size=(BOOTSTRAP_DRAWS, len(genes)))
    ]
    scenarios = {}
    for restrict, choice, action in product((False, True), WITHIN, WITHIN):
        tag = f"batch/{int(restrict)}/{choice}/{action}"
        gains = observed[action]
        bounds = {s: r[0] for s, r in gains.items()}

        def estimate(draw):
            selected = batch_gain(rows, draw, expected[choice], bounds, one_per_gene=restrict)
            if selected is None:
                return None
            chosen = selected["funded"]
            return chosen, [selected["gain_per_bundle"], fsum(gains[s][1] for s, _ in chosen) / 3]

        funded, point = estimate(genes)
        registered = {s for s, plan in locked["policies"][tag].items() if plan["purchases"]}
        if {s for s, _ in funded} != registered:
            raise ValueError(f"Full-panel replay differs from the registered allocation {tag}")
        replicas = [r[1] for draw in draws if (r := estimate(draw)) is not None]
        absolute = paired_rows(masked, fixed["zero_fitted"], fixed[tag], truth)
        check = [fsum(r[k] for r in absolute) / 3 for k in ("lower", "upper")]
        if check != point:
            raise ValueError(f"Funded batch score did not reconcile for {tag}")
        scenarios[tag] = dict(
            funded_sites=[s for s, _ in funded],
            readings=6,
            gain_per_bundle_bounds=point,
            feasible_draws=len(replicas),
            infeasible_draws=BOOTSTRAP_DRAWS - len(replicas),
            infeasible_fraction=(BOOTSTRAP_DRAWS - len(replicas)) / BOOTSTRAP_DRAWS,
            descriptive_interval=[
                float(np.quantile([r[0] for r in replicas], 0.025)),
                float(np.quantile([r[1] for r in replicas], 0.975)),
            ]
            if replicas
            else None,
        )
    return scenarios


def average_by_n(metrics):
    n = sum(m["n"] for m in metrics)
    return dict(n=n, mean=fsum(m["mean"] * m["n"] for m in metrics if m["n"]) / n if n else None)


def diagnostics(masked, predictions, receipts, truth):
    per_site = {}
    reference_counts = Counter()
    for s, p in predictions.items():
        coords = list(map(tuple, p["target_cells"]))
        rows = {tuple(cell(r)): r for r in masked["sites"][s]["rows"]}
        wt = [Decimal(str(rows[c]["wt"])) for c in coords]
        observations = [truth[c] for c in coords]
        bought = {tuple(r["cell"]) for r in receipts[s] if r["strength"] is not None}
        directly_bought = {i for i, c in enumerate(coords) if c in bought}
        per_site[s] = ranking_diagnostics(
            p["means"], wt, observations, [v[2] for v in p["pair_probabilities"]], directly_bought
        )
        for i, j in combinations(range(len(coords)), 2):
            if observations[i] is None or observations[j] is None:
                reference_counts["missing_pairs"] += 1
                continue
            reference_counts["native_reference_ties"] += observations[i] == observations[j]
            reference_counts["reference_ties_with_one_point_band"] += (
                abs(observations[i] - observations[j]) <= 1
            )
            reference_counts["prediction_ties"] += p["means"][i] == p["means"][j]
    rows = list(per_site.values())
    regret = [r["top_regret"] for r in rows if r["top_regret"] is not None]
    bands = []
    for b in range(5):
        items = [r["calibration"][b] for r in rows]
        n = sum(m["n"] for m in items)
        bands.append(
            dict(
                lower=b / 5,
                upper=(b + 1) / 5,
                n=n,
                **{
                    k: fsum(m[k] * m["n"] for m in items if m["n"]) / n if n else None
                    for k in ("predicted", "observed")
                },
            )
        )
    return dict(
        **{
            k: average_by_n([r[k] for r in rows])
            for k in ("hidden_brier", "hidden_non_tie_brier", "reversal_recall", "false_reversal")
        },
        top_choice_regret=dict(n=len(regret), mean=mean(regret) if regret else None),
        calibration=bands,
        reference_counts=dict(reference_counts),
        credit_by_number_bought=[
            average_by_n([r["credit_by_number_bought"][i] for r in rows]) for i in range(3)
        ],
        per_site=per_site,
    )


def summarize_scores(scores):
    result = {}
    for p, rows in scores.items():
        complete = [r["credit"] for r in rows.values() if r["credit"] is not None]
        all_known = len(complete) == len(rows)
        result[p] = dict(
            scheduled_sites=len(rows),
            complete_sites=len(complete),
            missing_pairs=sum(r["missing_pairs"] for r in rows.values()),
            total_credit=fsum(complete) if all_known else None,
            mean_credit=mean(complete) if all_known else None,
            complete_case_mean_credit=mean(complete) if complete else None,
            mean_tie_band_credit=mean(r["tie_band_credit"] for r in rows.values())
            if all_known
            else None,
        )
    return result


def summarize(inputs, actions, freeze, published, grade):
    masked, locked = load_commitment(inputs, actions)
    manifest = verify_freeze(freeze, published)
    grade_file = load_gzip(grade)
    if grade_file["freeze_sha256"] != digest(published):
        raise ValueError("Grades belong to a different prediction freeze")
    truth = {tuple(c): as_decimal(v) for c, v in grade_file["truth_by_cell"]}
    fixed = load_gzip(freeze / "fixed.json.gz")
    receipts = load_gzip(freeze / "receipts.json.gz")
    rows = paired_rows(masked, fixed[DIRECT], fixed[GATED], truth)
    for r in rows:
        site = r["site"]
        if (
            r["gated"] != grade_file["scores"][GATED][site]["credit"]
            or r["direct"] != grade_file["scores"][DIRECT][site]["credit"]
        ):
            raise ValueError("Primary paired gains do not agree with the reconciled grades")
    inference = panel_inference(rows)
    band_rows = paired_rows(masked, fixed[DIRECT], fixed[GATED], truth, band=Decimal(1))
    scores = summarize_scores(grade_file["scores"])
    forced_native = paired_rows(masked, fixed[DIRECT], fixed["main/best_a"], truth)
    forced_band = paired_rows(masked, fixed[DIRECT], fixed["main/best_a"], truth, band=Decimal(1))
    forced_a = {
        label: [fsum(r[k] for r in comparison) / len(comparison) for k in ("lower", "upper")]
        for label, comparison in (
            ("native_tie_gain_bounds", forced_native),
            ("one_point_tie_gain_bounds", forced_band),
        )
    }
    audit = {p: diagnostics(masked, fixed[p], receipts[p], truth) for p in (DIRECT, GATED)}
    strata = []
    for n, (b, a) in enumerate(
        zip(audit[DIRECT]["credit_by_number_bought"], audit[GATED]["credit_by_number_bought"])
    ):
        if a["n"] != b["n"]:
            raise ValueError("Primary direct-purchase strata are not aligned")
        strata.append(
            dict(
                directly_purchased_members=n,
                pairs=b["n"],
                optimized_b_mean_credit=b["mean"],
                gated_mean_credit=a["mean"],
                paired_gain=a["mean"] - b["mean"] if b["n"] else None,
            )
        )
    return dict(
        provenance=dict(
            action_gzip_sha256=manifest["action_gzip_sha256"],
            frozen_manifest_sha256=digest(published),
            reconciled_grade_sha256=digest(grade),
            frozen_prediction_disagreement_ceiling=manifest[
                "frozen_prediction_disagreement_ceiling"
            ],
        ),
        grading=dict(
            policies=grade_file["scored_policies"],
            native_target_cells=grade_file["independently_reconciled_target_cells"],
            independent_checks_agree=True,
        ),
        primary=dict(
            one_credit_practical_margin=1,
            scheduled_pairs=15 * len(rows),
            absolute_scores={p: scores[p] for p in (DIRECT, GATED)},
            paired=inference,
            one_point_reference_tie_sensitivity=panel_inference(band_rows),
            direct_purchase_strata=strata,
            per_site=rows,
        ),
        precision=dict(
            bootstrap_draws=BOOTSTRAP_DRAWS,
            rng="PCG64",
            seed=BOOTSTRAP_SEED,
            interval_scope="descriptive whole-kinase percentile interval",
        ),
        diagnostics=audit,
        batch=allocation_inference(masked, locked, fixed, truth, rows),
        forced_a_vs_optimized_b=forced_a,
        controls_and_secondary={p: v for p, v in scores.items() if p not in (DIRECT, GATED)},
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("inputs", "actions", "freeze", "published", "grade", "output"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    result = summarize(args.inputs, args.actions, args.freeze, args.published, args.grade)
    with args.output.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(result, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    print(
        json.dumps(
            {
                k: result["primary"][k]
                for k in ("absolute_scores", "direct_purchase_strata", "paired")
            }
        )
    )
