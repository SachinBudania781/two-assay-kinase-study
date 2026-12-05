"""Calibrate the joint model using only kinase-held-out development predictions."""

from collections import defaultdict
from itertools import combinations, product
import json
from math import erfc, sqrt

import numpy as np

from .baseline import model_rows, predict, train_screen
from .covariance import condition, kernels, prior
from .development import development_strengths
from .model_data import observation_key
from .storage import current, digest, save_json, stage, table

GRID = tuple(product((0.0, 0.25, 0.5, 0.75), (0.1, 0.3, 0.6)))
TIE_TOLERANCE = 1e-12
MIN_GENES = 3  # Each outer training fold needs at least two genes for inner residual estimates.
LOSS_FIELDS = "rho eta held_gene panel sites hidden_pairs deposited_ties brier"


def quartile_queries(rows, panel):
    eligible = [i for i, row in enumerate(rows) if row["panel"] == panel]
    if len(eligible) < 2:
        raise ValueError("Two eligible readings are required for a calibration action")
    left = min(eligible, key=lambda i: (round(abs(rows[i]["rank"] - 0.25), 15), rows[i]["compound"]))
    right = min(
        (i for i in eligible if i != left),
        key=lambda i: (round(abs(rows[i]["rank"] - 0.75), 15), rows[i]["compound"]),
    )
    return left, right


def hidden_pairs(targets, queries):
    bought = set(queries)
    return list(combinations((offset for offset, cell in enumerate(targets) if cell not in bought), 2))


def pair_probability(mean, variance):
    if variance < -1e-8:
        raise ValueError("Negative posterior contrast variance")
    if variance <= 0:
        return (1.0 if mean > 0 else 0.0) if mean else 0.5
    return 0.5 * erfc(-mean / sqrt(2 * variance))


def pair_losses(means, covariance, truth, pairs):
    result = []
    for i, j in pairs:
        contrast = covariance[i, i] + covariance[j, j] - 2 * covariance[i, j]
        probability = pair_probability(means[i] - means[j], contrast)
        outcome = (1.0 if truth[i] > truth[j] else 0.0) if truth[i] != truth[j] else 0.5
        result.append(((probability - outcome) ** 2, outcome == 0.5))
    return result


def choose(scores):
    lowest = min(row["brier"] for row in scores)
    tied = [row for row in scores if row["brier"] - lowest <= TIE_TOLERANCE]
    return min(tied, key=lambda row: (row["rho"], -row["eta"]))


def fit_screens(rows, labels):
    return {p: train_screen([r for r in rows if r["panel"] == p], labels) for p in ("A", "B")}


def fitted_parameters(fit):
    return dict(
        means={p: fit[p][0] for p in fit},
        residual_sd={p: fit[p][1]["residual_sd_normalized"] for p in fit},
    )


def evaluate(rows, strengths, genes):
    """Fit inside each outer fold, including an inner kinase-held-out residual pass."""
    train = [r for r in rows if r["partition"] == "development" and r["gene"] in genes]
    if len(genes) < MIN_GENES or {r["gene"] for r in train} != set(genes):
        raise ValueError("Insufficient paired development kinase groups")
    labels = {
        observation_key(r): (float(strengths[observation_key(r)]) - r["wt"]) / r["scale"] for r in train
    }
    groups = defaultdict(lambda: defaultdict(list))
    for r in train:
        groups[r["gene"]][r["site"]].append(r)
    fold_models = {}
    fold_scores = []
    actions = []
    for gene in sorted(genes):
        fitted = fit_screens([r for r in train if r["gene"] != gene], labels)
        model = fitted_parameters(fitted)
        training_genes = sorted(set(genes) - {gene})
        if any(m["genes"] != training_genes for m in model["means"].values()):
            raise ValueError("Unexpected fold ancestry")
        fold_models[gene] = model
        errors = defaultdict(list)
        for site, rr in groups[gene].items():
            branches = kernels(rr)
            index = {p: [i for i, r in enumerate(rr) if r["panel"] == p] for p in ("A", "B")}
            means = np.zeros(len(rr))
            for p, idx in index.items():
                mu = predict([rr[i] for i in idx], model["means"][p])
                means[idx] = [rr[i]["wt"] + rr[i]["scale"] * delta for i, delta in zip(idx, mu)]
            targets = [i for i in index["B"] if rr[i]["shortlisted"] == "1"]
            if len(targets) != 6:
                raise ValueError("Development target count changed")
            queries = {p: quartile_queries(rr, p) for p in ("A", "B")}
            pairs = {p: hidden_pairs(targets, q) for p, q in queries.items()}
            truth = [strengths[observation_key(rr[i])] for i in targets]
            readings = {p: [float(strengths[observation_key(rr[i])]) for i in q] for p, q in queries.items()}
            for p, q in queries.items():
                actions.append(
                    dict(
                        held_gene=gene,
                        site=site,
                        panel=p,
                        low=rr[q[0]]["compound"],
                        high=rr[q[1]]["compound"],
                        hidden_pairs=len(pairs[p]),
                    )
                )
            for rho, eta in GRID:
                cov = prior(rr, means, model["residual_sd"], rho, eta, branches=branches)
                for p, q in queries.items():
                    posterior, var = condition(cov, targets, q, readings[p])
                    errors[rho, eta, p].extend(pair_losses(posterior, var, truth, pairs[p]))
        for (rho, eta, panel), values in errors.items():
            fold_scores.append(
                dict(
                    rho=rho,
                    eta=eta,
                    held_gene=gene,
                    panel=panel,
                    sites=len(groups[gene]),
                    hidden_pairs=len(values),
                    deposited_ties=sum(tied for _, tied in values),
                    brier=float(np.mean([error for error, _ in values])),
                )
            )
    scores = []
    for rho, eta in GRID:
        means = {
            panel: float(
                np.mean(
                    [r["brier"] for r in fold_scores if (r["rho"], r["eta"], r["panel"]) == (rho, eta, panel)]
                )
            )
            for panel in ("A", "B")
        }
        scores.append(dict(rho=rho, eta=eta, brier=(means["A"] + means["B"]) / 2, by_panel=means))
    selected = choose(scores)
    lock = fitted_parameters(fit_screens(train, labels)) | dict(
        rho=selected["rho"],
        eta=selected["eta"],
        outer_fold_models=fold_models,
    )
    summary = dict(
        genes=sorted(genes),
        sites=sum(map(len, groups.values())),
        development_cells=len(train),
        candidate_settings=len(GRID),
        numerical_tie_tolerance=TIE_TOLERANCE,
        selected=selected,
        grid=scores,
        validation_actions=len(actions),
        hidden_pairs_by_panel={
            p: sum(a["hidden_pairs"] for a in actions if a["panel"] == p) for p in ("A", "B")
        },
        deposited_ties_by_panel={
            p: sum(
                v["deposited_ties"]
                for v in fold_scores
                if v["panel"] == p and (v["rho"], v["eta"]) == GRID[0]
            )
            for p in ("A", "B")
        },
        test_responses_decoded=0,
    )
    return summary, lock, fold_scores, actions


def save_calibration(folder, evaluation):
    summary, lock, fold_scores, actions = evaluation
    (folder / "model.json").write_text(
        json.dumps(lock, indent=2, sort_keys=True) + "\n", encoding="utf-8", newline="\n"
    )
    with table(folder / "fold-losses.csv", LOSS_FIELDS) as out:
        out.writerows(fold_scores)
    with table(folder / "validation-actions.csv", "held_gene site panel low high hidden_pairs") as out:
        out.writerows(actions)
    summary["outputs_sha256"] = {
        name: digest(folder / name) for name in ("model.json", "fold-losses.csv", "validation-actions.csv")
    }
    save_json(folder / "summary.json", summary)
    return summary


def run(root):
    rows = model_rows(root)
    genes = {r["gene"] for r in rows if r["partition"] == "development"}
    feature_sha = digest(current(root, "features") / "features.csv")
    with stage(root, "calibrate", purpose="nested validation using development outcomes only") as (
        folder,
        _,
        counts,
    ):
        strengths = development_strengths(root, rows, exact=True)
        evaluation = evaluate(rows, strengths, genes)
        evaluation[0]["features_sha256"] = feature_sha
        summary = save_calibration(folder, evaluation)
        counts.update(
            development_cells=len(strengths),
            settings=len(GRID),
            outer_folds=len(genes),
            test_responses_decoded=0,
        )
    return summary
