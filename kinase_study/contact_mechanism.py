"""Matched common-hidden forced-A diagnostic using masked structural annotations."""

from collections import Counter
from itertools import combinations, permutations
from statistics import mean

from .calibrate import pair_probability
from .locked_analysis import direction


def contact_category(source, targets):
    """Support needs a shared direct source contact and contrasting target annotations."""
    if None in targets:
        return "target_contact_missing"
    if 1 not in source:
        return "source_contact_missing" if None in source else "source_no_direct_contact"
    if sum(targets) == 1:
        return "contact_supported"
    if sum(targets) == 0:
        return "contact_discordant"
    return "both_targets_contact"


def match_pairs(supported, discordant, tolerance=0.10):
    """Maximize within-site matches, then minimize total rank and distance discrepancy."""

    def edge(a, b):
        return tuple(abs(x - y) for x, y in zip(a["geometry"], b["geometry"]))

    for n in range(min(len(supported), len(discordant)), 0, -1):
        choices = []
        for left in combinations(supported, n):
            for right in permutations(discordant, n):
                pairs = list(zip(left, right))
                errors = [edge(a, b) for a, b in pairs]
                if all(max(e) <= tolerance + 1e-12 for e in errors):
                    keys = tuple((a["pair"], b["pair"]) for a, b in pairs)
                    choices.append((sum(sum(e) for e in errors), keys))
        if choices:
            return list(min(choices)[1])
    return []


def build_matches(masked, plans):
    """Use only archived WT ranks, chemical kernels, and exact WT complex annotations."""
    matched = {}
    for site, plan in plans.items():
        spec = masked["sites"][site]
        rows = spec["rows"]
        coords = {(r["panel"], r["source"], r["variant_cell"]): i for i, r in enumerate(rows)}
        targets = [coords[tuple(c)] for c in plan["target_cells"]]
        probes = [coords[tuple(c)] for c in plan["purchases"]]
        source = [rows[i]["direct"] for i in probes]
        entries = []
        for i, j in combinations(range(len(targets)), 2):
            ii, jj = targets[i], targets[j]
            a, b = rows[ii], rows[jj]
            targets_direct = [a["direct"], b["direct"]]
            entries.append(
                dict(
                    pair=(i, j),
                    target_ids=[a["compound"], b["compound"]],
                    scaffolds=[r["scaffold"] for r in (a, b)],
                    target_annotations=targets_direct,
                    category=contact_category(source, targets_direct),
                    geometry=(abs(a["rank"] - b["rank"]), 1 - spec["branches"][0][ii][jj]),
                )
            )
        supported, discordant = (
            [r for r in entries if r["category"] == cat]
            for cat in ("contact_supported", "contact_discordant")
        )
        matched[site] = dict(
            gene=rows[0]["gene"],
            source_annotations=source,
            target_annotations=[rows[i]["direct"] for i in targets],
            pairs=entries,
            matches=match_pairs(supported, discordant),
        )
    return matched


def report_mechanism(masked_design, plans, predictions, truth):
    # Matching is already complete when prediction probabilities and native grades enter.
    categories = Counter()
    per_site = {}
    matched_genes, matched_scaffolds = set(), set()
    matched_differences, changes = [], []
    unmatched_supported = unmatched_discordant = missing_truth = 0
    for site, design in masked_design.items():
        plan, pred = plans[site], predictions[site]
        prior = plan["prior"]
        coords = [tuple(c) for c in plan["target_cells"]]
        probabilities = [p[2] for p in pred["pair_probabilities"]]
        if pred["target_cells"] != plan["target_cells"] or len(probabilities) != len(
            design["pairs"]
        ):
            raise ValueError("Common-hidden predictions differ from the frozen target layout")
        bought = set(map(tuple, plan["purchases"]))
        if bought & set(coords):
            raise ValueError("Common-hidden target was purchased")
        delta = {}
        rows = {}
        for record, p in zip(design["pairs"], probabilities):
            i, j = record["pair"]
            rows[i, j] = record
            categories[record["category"]] += 1
            before = pair_probability(
                prior["means"][i] - prior["means"][j],
                prior["latent"][i][i]
                + prior["noise"][i]
                + prior["latent"][j][j]
                + prior["noise"][j]
                - 2 * prior["latent"][i][j],
            )
            a, b = truth[coords[i]], truth[coords[j]]
            if a is None or b is None:
                missing_truth += 1
                continue
            actual = direction(a, b)
            delta[i, j] = (before - actual) ** 2 - (p - actual) ** 2
            changes.append(delta[i, j])
        results = []
        for left, right in design["matches"]:
            matched_genes.add(design["gene"])
            matched_scaffolds.update(
                v for key in (left, right) for v in rows[key]["scaffolds"] if v
            )
            if left in delta and right in delta:
                gap = delta[left] - delta[right]
                matched_differences.append(gap)
            else:
                gap = None
            results.append(
                dict(
                    supported=rows[left]["target_ids"],
                    discordant=rows[right]["target_ids"],
                    supported_minus_discordant_brier_improvement=gap,
                )
            )
        counts = Counter(r["category"] for r in design["pairs"])
        unmatched_supported += counts["contact_supported"] - len(results)
        unmatched_discordant += counts["contact_discordant"] - len(results)
        per_site[site] = dict(
            categories=dict(counts),
            matched=results,
            truth_pairs=len(delta),
            brier_loss_changed=sum(v != 0 for v in delta.values()),
            mean_unstratified_prior_minus_posterior_brier=mean(delta.values()) if delta else None,
        )
    return dict(
        sites=len(masked_design),
        pairs=sum(categories.values()),
        truth_missing_pairs=missing_truth,
        hidden_targets_with_unknown_direct_contact=sum(
            r is None for v in masked_design.values() for r in v["target_annotations"]
        ),
        hidden_target_slots=sum(len(v["target_annotations"]) for v in masked_design.values()),
        forced_a_probes_with_unknown_direct_contact=sum(
            r is None for v in masked_design.values() for r in v["source_annotations"]
        ),
        pairs_by_category=dict(categories),
        matched_pairs=sum(len(s["matched"]) for s in per_site.values()),
        unmatched_supported=unmatched_supported,
        unmatched_discordant=unmatched_discordant,
        comparable_matches=len(matched_differences),
        matched_genes=sorted(matched_genes),
        matched_scaffolds=sorted(matched_scaffolds),
        gene_and_scaffold_coverage_met=len(matched_genes) >= 3 and len(matched_scaffolds) >= 3,
        repeat_direction="unassessed; no eligible repeat replay in this analysis",
        mean_matched_supported_minus_discordant_brier_improvement=(
            mean(matched_differences) if matched_differences else None
        ),
        unstratified_mean_prior_minus_posterior_brier=mean(changes) if changes else None,
        per_site=per_site,
    )
