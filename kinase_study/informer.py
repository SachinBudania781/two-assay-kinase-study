"""BOISE-style binary informer selection using a finite mixture of development profiles."""

from itertools import combinations, product

import numpy as np

from .model_data import observation_key
from .probe_search import lexical_maximum

ACTIVITY_STRENGTH = 65  # Native percent control <= 35.


def activity(strength):
    return None if strength is None else int(strength >= ACTIVITY_STRENGTH)


def fit_binary_profiles(matrix):
    """Shrink each observed training site/compound toward its beta-smoothed pooled rate."""
    matrix = np.asarray(matrix, dtype=float)
    if matrix.ndim != 2 or not len(matrix) or not np.all(np.isnan(matrix) | (matrix == 0) | (matrix == 1)):
        raise ValueError("Expected binary training profiles with NaN for missing readings")
    pooled = (np.nansum(matrix, axis=0) + 1) / (np.isfinite(matrix).sum(axis=0) + 2)
    return np.where(np.isnan(matrix), pooled, (matrix + 2 * pooled) / 3)


def site_profiles(cases, held_gene, ids, responses):
    training = []
    for site in cases.values():
        if site.rows[0]["gene"] == held_gene:
            continue
        measured = {
            site.ids[i]: activity(responses.get(observation_key(site.rows[i]))) for i in site.menus["B"]
        }
        training.append([measured.get(cid) for cid in ids])
    return fit_binary_profiles(training)


def joint_probabilities(profiles, queries, targets, outcomes):
    likelihood = np.ones(len(profiles))
    for i, outcome in zip(queries, outcomes):
        if outcome is not None:
            likelihood *= profiles[:, i] if outcome else 1 - profiles[:, i]
    evidence = float(likelihood.mean())
    activity_mass = np.mean(likelihood[:, None] * profiles[:, targets], axis=0)
    for i, outcome in zip(queries, outcomes):
        if outcome is not None and i in targets:
            activity_mass[targets.index(i)] = outcome * evidence
    return evidence, activity_mass


def posterior_activity(profiles, queries, targets, outcomes):
    if len(queries) != len(outcomes) or any(o not in (0, 1, None) for o in outcomes):
        raise ValueError("Binary observations or missing values are required")
    evidence, mass = joint_probabilities(profiles, queries, list(targets), outcomes)
    if evidence <= 0:
        raise ValueError("Impossible purchased activity vector")
    return mass / evidence


def informer_search(profiles, menu, targets, ids):
    """Enumerate both informers and their four possible outcomes; rank by posterior activity."""
    pairs = list(combinations(sorted(menu, key=lambda i: ids[i]), 2))
    targets = list(targets)
    scores = []
    for q in pairs:
        expected = 0.0
        for outcomes in product((0, 1), repeat=2):
            _, mass = joint_probabilities(profiles, q, targets, outcomes)
            expected += float(np.sort(mass)[-2:].sum())
        scores.append(expected)
    index, _ = lexical_maximum(np.asarray(scores))
    return pairs[index], scores[index], len(pairs)
