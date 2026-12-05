"""Numerical verification of the expected correct-order objective on synthetic data."""

from itertools import combinations, product
from math import asin, erfc, exp, pi, sqrt
import warnings

import numpy as np
from scipy.integrate import IntegrationWarning, quad

from .probe_search import explained_fractions, order_credit, search_screen
from .storage import save_json, stage

SEED = 241204
DRAWS = 600_000
QUADRATURE_TOL = 2e-12
COMPARISON_TOL = 1e-10
MC_LIMIT = 6.0  # standard errors; simulation is a diagnostic
NORMAL_DENSITY = 1 / sqrt(2 * pi)


def reference_credit(mean, signal_sd, remaining_sd):
    """Integrate conditional error over the measured surprise, independently of Owen's T."""
    if remaining_sd == 0:
        return 0.5 if signal_sd == 0 and mean == 0 else 1.0
    if signal_sd == 0:
        return 0.5 * erfc(-abs(mean) / (sqrt(2) * remaining_sd))

    def error(z):
        tail = 0.5 * erfc(abs(mean + signal_sd * z) / (sqrt(2) * remaining_sd))
        return NORMAL_DENSITY * exp(-0.5 * z * z) * tail

    # Splitting at the sign change and its transition layer also resolves nearly singular limits.
    center = -mean / signal_sd
    width = remaining_sd / signal_sd
    points = sorted({p for k in (-12, -4, -1, 0, 1, 4, 12) if -12 < (p := center + k * width) < 12})
    with warnings.catch_warnings():
        warnings.simplefilter("error", IntegrationWarning)
        value, estimate = quad(error, -12, 12, points=points, epsabs=QUADRATURE_TOL, epsrel=QUADRATURE_TOL)
    if estimate > 2 * QUADRATURE_TOL:
        raise ArithmeticError("Conditional-normal quadrature exceeded tolerance")
    return 1 - value


def simulation_result(credits, analytic):
    value = float(np.mean(credits))
    se = float(np.std(credits, ddof=1) / sqrt(len(credits)))
    error = abs(value - analytic)
    if error > MC_LIMIT * se + COMPARISON_TOL:
        raise AssertionError("Simulated and analytic order credits disagree")
    return dict(
        analytic=analytic,
        simulated=value,
        monte_carlo_se=se,
        error_in_standard_errors=error / se if se else 0.0,
    )


def simulations():
    cases = [(0.0, 0.8), (-1.5, 0.25), (0.4, 0.65), (-0.2, 0.98), (0.0, 0.0), (0.5, 1.0)]
    rng = np.random.Generator(np.random.PCG64(SEED))
    records = []
    for mean, r in cases:
        # Draw the posterior-mean innovation and the independent residual directly.
        z, e = rng.standard_normal((DRAWS, 2)).T
        estimated = mean + r * z
        observed = estimated + sqrt(1 - r * r) * e
        signs = np.sign(estimated) * np.sign(observed)
        credit = (1 + signs) / 2
        analytic = float(order_credit(mean, 1.0, r * r))
        if mean == 0 and r == 0.8 and abs(analytic - (0.5 + asin(r) / pi)) > 1e-14:
            raise AssertionError("Registered arcsine identity failed")
        records.append(dict(mean=mean, r=r, **simulation_result(credit, analytic)))
    return records


def small_benchmark():
    # A0 and A1 probe different uncertain targets. B6 is an off-shortlist probe.
    means = np.array([0.0, 0.0, 0.0, 0.0, 0.1, 0.2, -0.6, -0.3, 0.6, 0.8, 0.1])
    loading = np.zeros((11, 6))
    loading[:3, :3] = np.diag([1.0, 1.0, 0.2])
    loading[4:10] = np.diag([1.0, 1.3, 0.25, 0.3, 0.25, 0.3])
    loading[10, :2] = [0.35, -0.15]
    cov = loading @ loading.T + np.diag([0.06, 0.06, 0.5, 1, 0.13, 0.13, 0.04, 0.04, 0.04, 0.04, 0.5])
    targets = list(range(4, 10))
    ids = ["A3", "A1", "A2", "A0", "B3", "B1", "B2", "B0", "B6", "B4", "B5"]
    panels = {"A": list(range(4)), "B": list(range(4, 11))}
    return means, cov, targets, ids, panels


def brute_force(draws=120_000):
    means, cov, t, ids, panels = small_benchmark()
    rng = np.random.Generator(np.random.PCG64(SEED + 1))
    samples = means + rng.standard_normal((draws, len(means))) @ np.linalg.cholesky(cov).T
    left, right = np.triu_indices(len(t), 1)
    actual = np.sign(samples[:, np.array(t)[left]] - samples[:, np.array(t)[right]])
    results = {}
    for panel, menu in panels.items():
        production = search_screen(means, cov, ids, t, menu)
        by_ids = {
            tuple(ids[i] for i in q): score for q, score in zip(production.queries, production.utilities)
        }
        reference = {}
        simulated = {}
        errors = []
        for q in combinations(menu, 2):
            key = tuple(sorted(ids[i] for i in q))
            # Condition six actual target variables in one dense solve, then compare their orders.
            weights = np.linalg.solve(cov[np.ix_(q, q)], cov[np.ix_(q, t)])
            post = means[t] + (samples[:, q] - means[list(q)]) @ weights
            for j, cell in enumerate(t):
                if cell in q:
                    post[:, j] = samples[:, cell]
            pred = np.sign(post[:, left] - post[:, right])
            sample_credit = ((1 + pred * actual) / 2).sum(axis=1)
            total = 0.0
            for i, j in zip(left, right):
                if t[i] in q and t[j] in q:
                    total += 1.0
                    continue
                w = weights[:, i] - weights[:, j]
                signal_sd = float(np.linalg.norm(np.linalg.cholesky(cov[np.ix_(q, q)]).T @ w))
                # Independent residual contrast computed as a quadratic form in all original cells.
                contrast = np.zeros(len(means))
                contrast[t[i]] = 1
                contrast[t[j]] = -1
                contrast[list(q)] -= w
                remaining_sd = sqrt(contrast @ cov @ contrast)
                total += reference_credit(means[t[i]] - means[t[j]], signal_sd, remaining_sd)
            reference[key] = total
            simulated[key] = float(sample_credit.mean())
            diag = simulation_result(sample_credit, by_ids[key])
            errors.append(diag["error_in_standard_errors"])
        best = tuple(ids[i] for i in production.queries[production.winner])
        maximum_error = max(abs(reference[k] - by_ids[k]) for k in reference)
        if (
            maximum_error > COMPARISON_TOL
            or best != max(reference, key=reference.get)
            or best != max(simulated, key=simulated.get)
        ):
            raise AssertionError("Tiny exhaustive search disagrees with independent enumeration")
        results[panel] = dict(
            pairs=len(reference),
            winner=best,
            max_quadrature_error=maximum_error,
            max_simulation_error_in_se=max(errors),
        )
    return results


def boundary_checks():
    for mean, variance, fraction, expected in [
        (0, 0, 0, 0.5),
        (-1, 0, 0, 1.0),
        (1, 0, 0, 1.0),
        (0, 1, 0, 0.5),
        (0.7, 1, 0, erfc(-0.7 / sqrt(2)) / 2),
        (0, 1, 1, 1.0),
        (-0.3, 1, 1, 1.0),
    ]:
        if abs(float(order_credit(mean, variance, fraction)) - expected) > 1e-14:
            raise AssertionError("Boundary credit mismatch")
    for sign in (1.0, -1.0):
        load = np.array([1.0, sign, 1.0, 0.0])
        block = np.outer(load, load)
        _, _, _, f = explained_fractions(block, [2, 3], np.array([[0, 1]]))
        if f.item() != 1.0:
            raise AssertionError("A perfectly redundant query failed to resolve a shared contrast")
    means, cov, t, ids, panels = small_benchmark()
    cov[:4, 4:] = 0.0
    cov[4:, :4] = 0.0
    a = search_screen(means, cov, ids, t, panels["A"])
    b = search_screen(means, cov, ids, t, panels["B"])
    if np.max(np.abs(a.utilities - a.prior_credit)) > 1e-13 or a.utilities.max() > b.utilities.max() + 1e-13:
        raise AssertionError("Zero cross-screen correlation produced a transfer advantage")
    _, _, _, f = explained_fractions(cov, [t[0], t[1]], np.array([[t[1], t[0]]]))
    if f.item() != 1.0:
        raise AssertionError("Direct archived target pair did not resolve")
    return dict(
        deterministic_tie_credit=0.5,
        singular_query_cases=2,
        direct_pair_credit=1.0,
        zero_correlation_max_A_gain=float(a.utilities.max() - a.prior_credit),
    )


def run(root):
    comparisons = []
    for mean, r in product(
        (-6.0, -1.5, -1e-7, 0.0, 0.4, 2.0, 8.0), (0.0, 1e-9, 0.15, 0.7, 0.99, 1 - 1e-12, 1.0)
    ):
        f = r * r
        expected = float(order_credit(mean, 1.0, f))
        independently = reference_credit(mean, r, sqrt(1 - f))
        comparisons.append(abs(expected - independently))
    if max(comparisons) > COMPARISON_TOL:
        raise AssertionError("Analytic and quadrature grid disagree")
    result = dict(
        seed=SEED,
        generator="PCG64",
        draws_per_case=DRAWS,
        simulation_cases=simulations(),
        quadrature_cases=len(comparisons),
        maximum_absolute_quadrature_error=max(comparisons),
        absolute_comparison_tolerance=COMPARISON_TOL,
        quadrature_requested_tolerance=QUADRATURE_TOL,
        simulation_limit_in_se=MC_LIMIT,
        brute_force_draws=120_000,
        brute_force_seed=SEED + 1,
        brute_force=brute_force(),
        boundaries=boundary_checks(),
        integration_failures=0,
    )
    with stage(root, "verify_acquisition", purpose="synthetic acquisition math verification") as (
        folder,
        _,
        counts,
    ):
        counts.update(
            quadrature_cases=len(comparisons),
            simulation_cases=len(result["simulation_cases"]),
            brute_force_pairs=27,
        )
        save_json(folder / "summary.json", result)
    return result
