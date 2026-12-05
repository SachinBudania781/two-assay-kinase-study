"""Rehearse hidden-target, mixed-screen, and six-reading allocation experiments."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
from math import fsum

import numpy as np

from .model_data import observation_key
from .primary_policies import (
    Action,
    POLICIES,
    covariance,
    describe,
    gate,
    primary,
    rank_credit,
    ranking,
    refit_gains,
    rehearsal,
    replay_action,
    update_action,
)
from .probe_search import TIE_CREDIT, lexical_maximum, score_queries
from .storage import digest, save_json, stage

BUNDLES = 3


def hidden_hash(gene, variant, cid):
    payload = json.dumps([gene, variant, cid, "common-hidden-1"], ensure_ascii=False, separators=(",", ":"))
    return sha256(payload.encode("utf-8")).hexdigest()


def hidden_design(case):
    rows = case.rows

    def key(i):
        r = rows[i]
        variant = f"{r['ref']}{r['position']}{r['alt']}"
        return hidden_hash(r["gene"], variant, r["compound"]), r["compound"]

    targets = sorted(case.targets, key=key)[:4]
    if len(targets) != 4:
        raise ValueError("Common-hidden design requires four targets")
    ids = {rows[i]["compound"] for i in targets}
    parents = {rows[i]["ligand_key"].split("-")[0] for i in targets}
    menus = {
        p: [
            i
            for i in q
            if rows[i]["compound"] not in ids and rows[i]["ligand_key"].split("-")[0] not in parents
        ]
        for p, q in case.menus.items()
    }
    return targets, menus


def mixed_search(model, targets, menus, ids):
    a, b = (sorted(menus[p], key=lambda i: ids[i]) for p in ("A", "B"))
    queries = np.array(list(product(a, b)), dtype=int)
    if not len(queries):
        raise ValueError("Both mixed-action menus must be nonempty")
    _, values = score_queries(model.mean, covariance(model), targets, queries)
    index, ties = lexical_maximum(values)
    return Action("AB", tuple(map(int, queries[index])), float(values[index])), len(queries), ties


def select_mixed_arm(a, b, mixed, primary_gaps, mixed_gaps):
    passing = []
    for candidate, diffs in ((a, primary_gaps), (mixed, mixed_gaps)):
        selected, reason = gate(b, candidate, diffs)
        if selected is candidate:
            passing.append(candidate)
    if not passing:
        return b
    highest = max(a.utility for a in passing)
    # Prefer the already available pure transfer arm within the objective tie tolerance.
    return next(act for act in passing if highest - act.utility <= TIE_CREDIT)


def selection(case, targets, menus):
    a, b, selected, gaps, reason, searches = primary(case.model, case.refits, targets, menus, case.ids)
    mixed, n, ties = mixed_search(case.model, targets, menus, case.ids)
    mixed_gaps = refit_gains(targets, case.refits, b, mixed)
    extended = select_mixed_arm(a, b, mixed, gaps, mixed_gaps)
    controls = {
        "best_a": a,
        "optimized_b": b,
        "best_mixed": mixed,
        "gated_a_or_b": selected,
        "gated_with_mixed": extended,
    }
    return controls, searches["B"].prior_credit, gaps, mixed_gaps, reason, n, ties


def compare(case, targets, menus, responses):
    controls, prior, gaps, mixed_gaps, reason, n, ties = selection(case, targets, menus)
    observed = {
        p: replay_action(case.model, case.rows, targets, action, responses) for p, action in controls.items()
    }
    detail = dict(
        targets=[case.ids[i] for i in targets],
        target_pair_count=len(targets) * (len(targets) - 1) // 2,
        menu_sizes={p: len(q) for p, q in menus.items()},
        mixed_pairs=n,
        mixed_utility_ties=ties,
        prior_credit=prior,
        same_screen_gate_reason=reason,
        refit_a_minus_b=gaps,
        refit_mixed_minus_b=mixed_gaps,
        actions={p: describe(act, case.rows) for p, act in controls.items()},
        development_observed_credit=observed,
        development_observed_gated_minus_b=observed["gated_a_or_b"] - observed["optimized_b"],
        development_observed_mixed_arm_minus_b=observed["gated_with_mixed"] - observed["optimized_b"],
    )
    return detail, {p: controls[p] for p in POLICIES}


def canonical_site_key(case):
    r = case.rows[0]
    return r["gene"], int(r["position"]), f"{r['ref']}{r['position']}{r['alt']}"


def allocate(cases, actions, priors, *, unique_genes=False):
    if len(cases) <= BUNDLES:
        return []
    ordered = sorted(cases, key=lambda s: (-(actions[s].utility - priors[s]), canonical_site_key(cases[s])))
    funded = []
    used = set()
    for site in ordered:
        g = canonical_site_key(cases[site])[0]
        if unique_genes and g in used:
            continue
        funded.append(site)
        used.add(g)
        if len(funded) == BUNDLES:
            return funded
    return []


def crossed_scenario(cases, actions, priors, funded, responses):
    if len(funded) != BUNDLES or len(set(funded)) != BUNDLES or not set(funded) <= cases.keys():
        raise ValueError("Three distinct funded sites are required")
    if any(len(set(actions[s].cells)) != 2 or len(actions[s].cells) != 2 for s in funded):
        raise ValueError("Every funded site must have two distinct purchases")
    site_report = {}
    for site, c in cases.items():
        action = actions[site] if site in funded else Action("none", (), priors[site])
        means, _ = update_action(c.model, c.rows, c.targets, action, responses)
        actual = [responses[observation_key(c.rows[i])] for i in c.targets]
        base = rank_credit(c.model.mean[c.targets], actual)
        observed = rank_credit(means, actual)
        ordered = ranking(means, c.rows, c.targets)
        tied_groups = {}
        for row in ordered:
            tied_groups.setdefault(row["value"], []).append(row["compound"])
        site_report[site] = dict(
            funded=site in funded,
            action=describe(action, c.rows),
            display_order=[x["compound"] for x in ordered],
            ties=[ids for ids in tied_groups.values() if len(ids) > 1],
            expected_gain=action.utility - priors[site],
            development_observed_credit=observed,
            development_observed_gain=observed - base,
        )
    return dict(
        funded_sites=funded,
        readings=sum(len(r["action"]["probes"]) for r in site_report.values()),
        expected_gain_per_bundle=fsum(r["expected_gain"] for r in site_report.values()) / BUNDLES,
        development_observed_gain_per_bundle=fsum(
            r["development_observed_gain"] for r in site_report.values()
        )
        / BUNDLES,
        panel_expected_credit=fsum(r["action"]["expected_credit"] for r in site_report.values()),
        panel_development_observed_credit=fsum(
            r["development_observed_credit"] for r in site_report.values()
        ),
        sites=site_report,
    )


def batch(cases, actions, priors, responses, *, unique_genes=False):
    selection = {p: allocate(cases, actions[p], priors, unique_genes=unique_genes) for p in POLICIES}
    if any(not sites for sites in selection.values()):
        return dict(status="insufficient_sites_or_kinases", one_per_gene=unique_genes)
    crossed = {
        f"{selection_rule}__{action_rule}": crossed_scenario(
            cases, actions[action_rule], priors, selection[selection_rule], responses
        )
        for selection_rule, action_rule in product(POLICIES, repeat=2)
    }
    direct, gated = (crossed[f"{p}__{p}"] for p in POLICIES)
    return dict(
        status="rehearsed",
        one_per_gene=unique_genes,
        crossed=crossed,
        diagonal_expected_difference_per_bundle=gated["expected_gain_per_bundle"]
        - direct["expected_gain_per_bundle"],
        diagonal_development_observed_difference_per_bundle=(
            gated["development_observed_gain_per_bundle"] - direct["development_observed_gain_per_bundle"]
        ),
    )


def run(root):
    with stage(
        root, "secondary_policies", purpose="development rehearsal of the secondary purchasing designs"
    ) as (folder, _, counts):
        cases, responses, _, model_sha = rehearsal(root)
        detail = {}
        actions = {p: {} for p in POLICIES}
        priors = {}
        mixed_count = Counter()
        pairs = Counter()
        for site, c in cases.items():
            main, selected = compare(c, c.targets, c.menus, responses)
            targets, menus = hidden_design(c)
            hidden, _ = compare(c, targets, menus, responses)
            detail[site] = {"six_target": main, "common_hidden": hidden}
            priors[site] = main["prior_credit"]
            for p in POLICIES:
                actions[p][site] = selected[p]
            for key, result in detail[site].items():
                mixed_count[key] += int(result["actions"]["gated_with_mixed"]["screen"] == "AB")
                pairs[key] += result["mixed_pairs"]
        batches = {
            key: batch(cases, actions, priors, responses, unique_genes=restricted)
            for key, restricted in (("unrestricted", False), ("one_per_gene", True))
        }
        save_json(folder / "secondary.json", dict(sites=detail, batch=batches))
        counts.update(
            development_sites=len(cases),
            batch_crosses=sum(len(b.get("crossed", {})) for b in batches.values()),
        )
        result = dict(
            counts=dict(counts),
            scope="development rehearsal; pooled site-specific held-out fits",
            mixed_pairs={k: pairs[k] for k in ("six_target", "common_hidden")},
            mixed_selected={k: mixed_count[k] for k in ("six_target", "common_hidden")},
            common_hidden_mean_observed_gated_minus_b=float(
                np.mean([s["common_hidden"]["development_observed_gated_minus_b"] for s in detail.values()])
            ),
            mixed_gate_mean_observed_difference={
                k: float(np.mean([s[k]["development_observed_mixed_arm_minus_b"] for s in detail.values()]))
                for k in ("six_target", "common_hidden")
            },
            batch={k: {n: v for n, v in b.items() if n != "crossed"} for k, b in batches.items()},
            model_sha256=model_sha,
            details_sha256=digest(folder / "secondary.json"),
            test_actions_generated=0,
            test_responses_decoded=0,
        )
        save_json(folder / "summary.json", result)
    return result
