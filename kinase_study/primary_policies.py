"""Choose two probes using the registered same-screen gate and replay on development."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations

import numpy as np

from .baseline import model_rows
from .calibrate import fit_screens, fitted_parameters
from .covariance import condition, display_order, kernels
from .development import development_strengths
from .model_data import observation_key
from .probe_search import load_model, score_queries, search_screen, site_model
from .storage import digest, save_json, stage

MARGIN = 0.5
POLICIES = ("optimized_b", "gated_a_or_b")


@dataclass(frozen=True)
class Action:
    screen: str
    cells: tuple
    utility: float


def covariance(model):
    return model.latent + np.diag(model.noise)


def winner(screen, search):
    return Action(
        screen, tuple(map(int, search.queries[search.winner])), float(search.utilities[search.winner])
    )


def gate(comparator, candidate, refit_differences):
    if not refit_differences or not np.isfinite(list(refit_differences.values())).all():
        raise ValueError("The gate requires finite evaluations from all supplied refits")
    if candidate.utility - comparator.utility <= MARGIN:
        return comparator, "gain_does_not_exceed_margin"
    if min(refit_differences.values()) <= 0:
        return comparator, "nonpositive_refit"
    return candidate, "passes_gate"


def refit_gains(targets, refits, comparator, candidate):
    queries = np.array([comparator.cells, candidate.cells], dtype=int)
    gains = {}
    for gene, model in sorted(refits.items()):
        _, values = score_queries(model.mean, covariance(model), targets, queries)
        gains[gene] = float(values[1] - values[0])
    return gains


def primary(model, refits, targets, menus, ids):
    block = covariance(model)
    searches = {p: search_screen(model.mean, block, ids, targets, menus[p]) for p in ("A", "B")}
    candidate, comparator = [winner(p, searches[p]) for p in ("A", "B")]
    gaps = refit_gains(targets, refits, comparator, candidate)
    chosen, reason = gate(comparator, candidate, gaps)
    return candidate, comparator, chosen, gaps, reason, searches


def describe(action, rows):
    return dict(
        screen=action.screen,
        probes=[[rows[i]["panel"], rows[i]["compound"]] for i in action.cells],
        expected_credit=action.utility,
    )


def rank_credit(prediction, actual):
    """Half-credit if either pair direction ties; exact native truth is kept as Decimal."""
    credit = 0.0
    for i, j in combinations(range(len(actual)), 2):
        if actual[i] is None or actual[j] is None:
            raise ValueError("Development grading requires every target response")
        if prediction[i] == prediction[j] or actual[i] == actual[j]:
            credit += 0.5
        else:
            credit += int((prediction[i] > prediction[j]) == (actual[i] > actual[j]))
    return credit


def replay_action(model, rows, targets, action, response):
    means, _ = update_action(model, rows, targets, action, response)
    actual = [response.get(observation_key(rows[i])) for i in targets]
    return rank_credit(means, actual)


def update_action(model, rows, targets, action, response):
    values = [response.get(observation_key(rows[i])) for i in action.cells]
    return condition(model, targets, action.cells, values)


def ranking(values, rows, targets):
    return [
        {"compound": rows[targets[j]]["compound"], "value": float(values[j])}
        for j in display_order(values, [rows[i]["compound"] for i in targets])
    ]


@dataclass
class DevelopmentSite:
    rows: list
    targets: list
    menus: dict
    ids: list
    model: object
    refits: dict
    branches: tuple
    fit: dict


def rehearsal_inputs(root, *, robustness=True):
    """Prepare development fits separately from the outcome-blind site selector."""
    rows = model_rows(root)
    model, model_sha = load_model(root)
    responses = development_strengths(root, rows, exact=True)
    dev = [r for r in rows if r["partition"] == "development"]
    labels = {observation_key(r): (float(responses[observation_key(r)]) - r["wt"]) / r["scale"] for r in dev}
    genes = sorted({r["gene"] for r in dev})
    if genes != sorted(model["outer_fold_models"]):
        raise ValueError("Development kinase groups differ from the calibration")
    inner = (
        {
            g: {} for g in genes
        }
        if robustness
        else {}
    )
    if robustness:
        for g, h in combinations(genes, 2):
            fit = fitted_parameters(fit_screens([r for r in dev if r["gene"] not in (g, h)], labels))
            inner[g][h] = inner[h][g] = fit
    return {"rows": dev, "model": model, "refits": inner, "model_sha256": model_sha}, responses


def rehearsal_cases(inputs):
    model, inner = inputs["model"], inputs["refits"]
    grouped = defaultdict(list)
    for r in inputs["rows"]:
        if r["partition"] != "development":
            raise ValueError("Rehearsal requires development inputs")
        grouped[r["site"]].append(r)
    cases = {}
    for site, rr in sorted(grouped.items()):
        gene = rr[0]["gene"]
        fit = model["outer_fold_models"][gene]
        if any(gene in component["genes"] for component in fit["means"].values()):
            raise ValueError("Held-out gene present in rehearsal fit")
        branches = kernels(rr)
        rho, eta = model["rho"], model["eta"]
        fitted = site_model(rr, fit, rho, eta, branches=branches)
        refits = (
            {
                h: site_model(rr, fit, rho, eta, branches=branches)
                for h, fit in sorted(inner[gene].items())
            }
            if inner
            else {}
        )
        menus = {p: [i for i, r in enumerate(rr) if r["panel"] == p] for p in ("A", "B")}
        targets = [i for i in menus["B"] if rr[i]["shortlisted"] == "1"]
        if len(targets) != 6:
            raise ValueError("Frozen six-drug shortlist changed")
        cases[site] = DevelopmentSite(
            rr, targets, menus, [r["compound"] for r in rr], fitted, refits, branches, fit
        )
    return cases


def rehearsal(root, *, robustness=True):
    """Fit the rehearsal gate without ever training on the site's held-out kinase."""
    inputs, responses = rehearsal_inputs(root, robustness=robustness)
    return rehearsal_cases(inputs), responses, inputs["model"], inputs["model_sha256"]


def run(root):
    with stage(root, "primary_policies", purpose="primary policy development rehearsal") as (
        folder,
        _,
        counts,
    ):
        cases, responses, _, model_sha = rehearsal(root)
        decisions = Counter()
        report = []
        for site, c in cases.items():
            a, b, chosen, gaps, reason, searches = primary(c.model, c.refits, c.targets, c.menus, c.ids)
            decisions[chosen.screen] += 1
            report.append(
                dict(
                    site=site,
                    prior_credit=searches["B"].prior_credit,
                    best_a=describe(a, c.rows),
                    optimized_b=describe(b, c.rows),
                    gated_a_or_b=describe(chosen, c.rows),
                    reason=reason,
                    main_difference=a.utility - b.utility,
                    refit_differences=gaps,
                    development_observed_credits={
                        name: replay_action(c.model, c.rows, c.targets, act, responses)
                        for name, act in zip(POLICIES, (b, chosen))
                    },
                )
            )
        save_json(folder / "decisions.json", report)
        counts.update(
            development_sites=len(cases), refit_differences=sum(len(r["refit_differences"]) for r in report)
        )
        result = dict(
            counts=dict(counts),
            gated_screen_counts={p: decisions[p] for p in ("A", "B")},
            scope="development rehearsal",
            rho_eta="frozen development-selected settings",
            fit="site kinase held out; gate refits also omit one additional kinase",
            model_sha256=model_sha,
            test_actions_generated=0,
            test_responses_decoded=0,
            decisions_sha256=digest(folder / "decisions.json"),
        )
        save_json(folder / "summary.json", result)
    return result
