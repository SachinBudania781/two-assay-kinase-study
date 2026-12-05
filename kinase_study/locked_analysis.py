"""Frozen analysis of paired site rankings. Call only after predictions are committed."""

from collections import defaultdict
from itertools import combinations
from math import fsum

import numpy as np

BOOTSTRAP_SEED = 241229
BOOTSTRAP_DRAWS = 10_000


def direction(left, right):
    if left == right:
        return 0.5
    return float(left > right)


def paired_site(gated, direct, observed, *, tie_band=0):
    """Sharp direction-based per-pair bounds with every scheduled pair retained."""
    if not len(gated) == len(direct) == len(observed) or len(gated) not in (4, 6):
        raise ValueError("Mismatched target vectors")
    lo = hi = cg = cb = 0.0
    unavailable = 0
    for i, j in combinations(range(len(observed)), 2):
        g, b = direction(gated[i], gated[j]), direction(direct[i], direct[j])
        if observed[i] is None or observed[j] is None:
            unavailable += 1
            lo -= abs(g - b)
            hi += abs(g - b)
            continue
        truth = (
            0.5
            if abs(observed[i] - observed[j]) <= tie_band
            else direction(observed[i], observed[j])
        )
        cg += 0.5 + (g - 0.5) * (2 * truth - 1)
        cb += 0.5 + (b - 0.5) * (2 * truth - 1)
        gain = (g - b) * (2 * truth - 1)
        lo += gain
        hi += gain
    return dict(
        lower=lo,
        upper=hi,
        missing_pairs=unavailable,
        gated=cg if not unavailable else None,
        direct=cb if not unavailable else None,
    )


def panel_inference(rows):
    """Rows are one per scheduled site and carry gene, unordered menu and paired bounds."""
    if not rows or len({r["site"] for r in rows}) != len(rows):
        raise ValueError("Expected distinct scheduled sites")
    groups = defaultdict(list)
    for r in rows:
        groups[r["gene"]].append(r)
    genes = sorted(groups)

    def estimate(subset):
        return [fsum(r[k] for r in subset) / len(subset) for k in ("lower", "upper")]

    sizes = np.array([len(groups[g]) for g in genes])
    sums = np.array(
        [[fsum(r[k] for r in groups[g]) for k in ("lower", "upper")] for g in genes]
    )
    draws = np.random.default_rng(BOOTSTRAP_SEED).integers(
        len(genes), size=(BOOTSTRAP_DRAWS, len(genes))
    )
    reps = sums[draws].sum(axis=1) / sizes[draws].sum(axis=1)[:, None]
    menus = sorted({tuple(sorted(r["menu"])) for r in rows})
    complete = [r for r in rows if r["missing_pairs"] == 0]
    return dict(
        sites=len(rows),
        paired_bounds=estimate(rows),
        complete_case_sites=len(complete),
        complete_case=estimate(complete) if complete else None,
        descriptive_interval=[
            float(np.quantile(reps[:, 0], 0.025)),
            float(np.quantile(reps[:, 1], 0.975)),
        ],
        gene_equal=np.mean(sums / sizes[:, None], axis=0).tolist(),
        omit_gene={
            g: estimate([r for r in rows if r["gene"] != g])
            for g in genes
            if len(genes) > 1
        },
        omit_menu=[
            dict(
                menu=m,
                bounds=estimate([r for r in rows if tuple(sorted(r["menu"])) != m]),
            )
            for m in menus
            if len(menus) > 1
        ],
    )


def batch_gain(
    sites, sampled_genes, selection_gain, action_gain, *, one_per_gene=False
):
    """Rebuild selection within a bootstrap draw; keep replicate/site identities distinct."""
    candidates = [
        (s, rep) for rep, g in enumerate(sampled_genes) for s in sites if s["gene"] == g
    ]
    candidates.sort(
        key=lambda sr: (
            -selection_gain[sr[0]["site"]],
            sr[0]["gene"],
            int(sr[0]["position"]),
            sr[0]["variant"],
            sr[1],
        )
    )
    funded = []
    used = set()
    for row, rep in candidates:
        if one_per_gene and row["gene"] in used:
            continue
        used.add(row["gene"])
        funded.append((row["site"], rep))
        if len(funded) == 3:
            return dict(
                funded=funded,
                gain_per_bundle=fsum(action_gain[s] for s, _ in funded) / 3,
            )
    return None


def ranking_diagnostics(means, wt, truth, probabilities, directly_bought):
    """Unrounded six- or four-target scores; probabilities follow combinations order."""
    pairs = list(combinations(range(len(truth)), 2))
    if (
        len(probabilities) != len(pairs)
        or len(means) != len(wt)
        or len(wt) != len(truth)
    ):
        raise ValueError("Inconsistent diagnostic inputs")
    buckets = [[] for _ in range(5)]
    direct = [[] for _ in range(3)]
    briers = []
    non_ties = []
    reversals = []
    preserved = []
    tied = 0
    for (i, j), p in zip(pairs, probabilities):
        if truth[i] is None or truth[j] is None:
            continue
        if not 0 <= p <= 1:
            raise ValueError("Invalid order probability")
        ref = direction(truth[i], truth[j])
        pred = direction(means[i], means[j])
        wild = direction(wt[i], wt[j])
        n = int(i in directly_bought) + int(j in directly_bought)
        direct[n].append(0.5 + (ref - 0.5) * (2 * pred - 1))
        tied += int(ref == 0.5)
        buckets[min(4, int(5 * p))].append((p, ref))
        if n == 0:
            briers.append((p - ref) ** 2)
            if ref != 0.5:
                non_ties.append((p - ref) ** 2)
        if wild != 0.5 and ref != 0.5:
            (preserved if wild == ref else reversals).append(int(pred == 1 - wild))

    def average(seq):
        return dict(n=len(seq), mean=fsum(seq) / len(seq) if seq else None)

    best = [i for i, m in enumerate(means) if m == max(means)]
    regret = (
        None
        if any(x is None for x in truth)
        else float(max(truth)) - fsum(float(truth[i]) for i in best) / len(best)
    )
    return dict(
        hidden_brier=average(briers),
        hidden_non_tie_brier=average(non_ties),
        reversal_recall=average(reversals),
        false_reversal=average(preserved),
        top_regret=regret,
        reference_tied_pairs=tied,
        credit_by_number_bought=[average(v) for v in direct],
        calibration=[
            dict(
                n=len(v),
                predicted=average([p for p, _ in v])["mean"],
                observed=average([y for _, y in v])["mean"],
            )
            for v in buckets
        ],
    )
