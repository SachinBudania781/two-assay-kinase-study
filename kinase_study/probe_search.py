"""Exact per-screen search for two simultaneous probes using only the masked prior."""

from collections import defaultdict
from dataclasses import dataclass
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.special import ndtr, owens_t

from .baseline import model_rows, predict
from .covariance import prior
from .storage import current, digest, save_json, stage, table

TIE_CREDIT = 1e-8
PSD_TOL = 1e-11  # dimensionless roundoff allowance after standardization
INVENTORY = Path(__file__).resolve().parents[1] / "inventory"


def order_credit(mean, variance, explained_fraction):
    """Expected sign credit. For v>0 the two thresholds of the bivariate normal obey a=r*b."""
    mean, variance, f = np.broadcast_arrays(mean, variance, explained_fraction)
    if not all(np.isfinite(a).all() for a in (mean, variance, f)):
        raise ValueError("Nonfinite order-credit input")
    if np.any(variance < 0) or np.any(f < -PSD_TOL) or np.any(f > 1 + PSD_TOL):
        raise ValueError("Invalid contrast variance or explained fraction")
    f = np.clip(f, 0.0, 1.0)
    z = np.abs(mean) / np.sqrt(np.where(variance > 0, variance, 1.0))
    result = np.where(variance > 0, ndtr(z), np.where(mean == 0, 0.5, 1.0))
    result[(variance > 0) & (f == 1.0)] = 1.0
    partial = (variance > 0) & (f > 0) & (f < 1)
    # The registered bivariate normal expression reduces to one Owen integral
    # because the conditional mean and the contrast have covariance t^2.
    ratio = np.sqrt(1.0 - f[partial]) / np.sqrt(f[partial])
    result[partial] = 1.0 - 2.0 * owens_t(z[partial], ratio)
    if not np.isfinite(result).all() or np.any(result < 0.5) or np.any(result > 1.0):
        raise ArithmeticError("Owen integral returned an invalid credit")
    return result


def explained_fractions(cov, targets, queries):
    """Project each target contrast onto each two-read query using a scaled 2x2 eigensolve."""
    ti, tj = np.asarray(list(combinations(targets, 2))).T
    qi, qj = queries.T
    diag = cov.diagonal()
    marginal = diag[ti] + diag[tj]
    variance = marginal - 2 * cov[ti, tj]
    if np.any(diag < 0) or np.any(variance < -PSD_TOL * marginal):
        raise ValueError("Negative observation or contrast variance")
    variance = np.maximum(variance, 0.0)
    sd = np.sqrt(diag)
    scale = np.where(sd > 0, sd, 1.0)
    if np.any(cov[sd == 0] != 0.0):
        raise ValueError("Nonzero covariance with a deterministic cell")
    corr = cov[qi, qj] / scale[qi] / scale[qj]
    if np.any(np.abs(corr) > 1.0 + PSD_TOL):
        raise ValueError("Indefinite query covariance")
    corr = np.clip(corr, -1.0, 1.0)
    cross = (cov[ti] - cov[tj]) / scale
    if np.any(np.abs(cross[variance == 0]) > PSD_TOL * np.sqrt(marginal[variance == 0, None])):
        raise ValueError("Nonzero covariance with a deterministic contrast")
    cross /= np.sqrt(np.where(variance > 0, variance, 1.0))[:, None]
    first, second = cross[:, qi].T, cross[:, qj].T
    fractions = np.zeros_like(first)
    # The standardized query covariance has eigenvectors (1,+/-1)/sqrt(2).
    # Zero query variances have zero cross-covariance and contribute zero.
    for sign in (1.0, -1.0):
        eigenvalue = (1.0 + sign * corr)[:, None]
        projected = first + sign * second
        if np.any((eigenvalue == 0) & (np.abs(projected) > PSD_TOL)):
            raise ValueError("Contrast lies outside singular query support")
        fractions += np.divide(
            0.5 * projected**2, eigenvalue, out=np.zeros_like(projected), where=eigenvalue > 0
        )
    if not np.isfinite(fractions).all() or np.any(fractions > 1.0 + PSD_TOL):
        raise ValueError("Query explains more variance than the contrast contains")
    # The identical two archived target cells reveal their exact difference.
    direct = ((qi[:, None] == ti) & (qj[:, None] == tj)) | ((qi[:, None] == tj) & (qj[:, None] == ti))
    fractions[direct & (variance > 0)] = 1.0
    return ti, tj, variance, np.clip(fractions, 0.0, 1.0)


@dataclass
class ScreenSearch:
    queries: np.ndarray
    utilities: np.ndarray
    winner: int
    tie_count: int
    prior_credit: float


def lexical_maximum(scores):
    """Scores are in lexical order. Identify ties relative to the global maximum."""
    tied = np.flatnonzero(scores.max() - scores <= TIE_CREDIT)
    return int(tied[0]), len(tied)


def score_queries(means, cov, targets, queries):
    """Score specified two-cell actions without searching for a replacement."""
    ti, tj, variance, fractions = explained_fractions(cov, targets, queries)
    differences = means[ti] - means[tj]
    base = float(order_credit(differences, variance, 0.0).sum())
    scores = order_credit(differences, variance, fractions).sum(axis=1)
    if np.any(scores < base - PSD_TOL * len(ti)):
        raise ArithmeticError("Search utility below the no-read prior")
    return base, scores


def search_screen(means, cov, ids, targets, menu):
    means = np.asarray(means, dtype=float)
    cov = np.asarray(cov, dtype=float)
    if (
        means.ndim != 1
        or not np.isfinite(means).all()
        or cov.shape != (len(means), len(means))
        or len(ids) != len(means)
        or not np.isfinite(cov).all()
        or not np.array_equal(cov, cov.T)
    ):
        raise ValueError("Invalid site covariance or identifiers")
    targets, menu = list(targets), list(menu)
    if any(not isinstance(i, (int, np.integer)) or not 0 <= i < len(means) for i in targets + menu):
        raise ValueError("Invalid probe or target index")
    menu = sorted(menu, key=lambda i: ids[i])
    if (
        len(menu) < 2
        or len({ids[i] for i in menu}) != len(menu)
        or len(targets) < 2
        or len(set(targets)) != len(targets)
    ):
        raise ValueError("Expected distinct target cells and distinct eligible probe IDs")
    queries = np.array(list(combinations(menu, 2)), dtype=int)
    base, scores = score_queries(means, cov, targets, queries)
    winner, tie_count = lexical_maximum(scores)
    return ScreenSearch(queries, scores, winner, tie_count, base)


def site_model(rows, fit, rho, eta, *, branches=None):
    means = np.empty(len(rows))
    for p in ("A", "B"):
        idx = [i for i, r in enumerate(rows) if r["panel"] == p]
        rr = [rows[i] for i in idx]
        delta = predict(rr, fit["means"][p])
        means[idx] = [r["wt"] + r["scale"] * d for r, d in zip(rr, delta)]
    return prior(rows, means, fit["residual_sd"], rho, eta, branches=branches)


def load_model(root):
    calibration = json.loads((INVENTORY / "calibration-summary.json").read_text())
    model_bytes = gzip.decompress((INVENTORY / "calibrated-model.json.gz").read_bytes())
    model_sha = sha256(model_bytes).hexdigest()
    if (
        model_sha != calibration["outputs_sha256"]["model.json"]
        or digest(current(root, "features") / "features.csv") != calibration["features_sha256"]
    ):
        raise ValueError("Model or features differ from the published calibration")
    return json.loads(model_bytes), model_sha


def run(root):
    rows = model_rows(root)
    model, model_sha = load_model(root)
    sites = defaultdict(list)
    for r in rows:
        if r["partition"] == "development":
            sites[r["site"]].append(r)
    total = {"A": 0, "B": 0}
    with stage(root, "probe_search", purpose="outcome-masked exhaustive development probe search") as (
        folder,
        _,
        counts,
    ):
        with (
            table(folder / "utilities.csv", "site panel probe_1 probe_2 expected_credit") as log,
            table(
                folder / "winners.csv",
                "site panel menu_size pairs ties probe_1 probe_2 prior_credit selected_credit maximum_credit",
            ) as winners,
        ):
            for site, rr in sorted(sites.items()):
                fit = model["outer_fold_models"][rr[0]["gene"]]
                model_site = site_model(rr, fit, model["rho"], model["eta"])
                cov = model_site.latent + np.diag(model_site.noise)
                targets = [i for i, r in enumerate(rr) if r["panel"] == "B" and r["shortlisted"] == "1"]
                if len(targets) != 6:
                    raise ValueError("Frozen six-drug shortlist changed")
                ids = [r["compound"] for r in rr]
                for panel in ("A", "B"):
                    menu = [i for i, r in enumerate(rr) if r["panel"] == panel]
                    try:
                        result = search_screen(model_site.mean, cov, ids, targets, menu)
                    except (ValueError, ArithmeticError) as exc:
                        save_json(folder / "failure.json", dict(site=site, panel=panel, error=str(exc)))
                        raise
                    for (i, j), u in zip(result.queries, result.utilities):
                        log.writerow(
                            dict(
                                site=site,
                                panel=panel,
                                probe_1=ids[i],
                                probe_2=ids[j],
                                expected_credit=float(u),
                            )
                        )
                    i, j = result.queries[result.winner]
                    winners.writerow(
                        dict(
                            site=site,
                            panel=panel,
                            menu_size=len(menu),
                            pairs=len(result.queries),
                            ties=result.tie_count,
                            probe_1=ids[i],
                            probe_2=ids[j],
                            prior_credit=result.prior_credit,
                            selected_credit=float(result.utilities[result.winner]),
                            maximum_credit=float(result.utilities.max()),
                        )
                    )
                    total[panel] += len(result.queries)
        counts.update(
            development_sites=len(sites), screen_searches=2 * len(sites), pairs_scored=sum(total.values())
        )
        summary = dict(
            counts=dict(counts),
            pairs_by_panel=total,
            model_sha256=model_sha,
            tie_tolerance=TIE_CREDIT,
            psd_roundoff_tolerance=PSD_TOL,
            integration_failures=0,
            test_actions_generated=0,
            inputs="held-out-gene mean and residual scale, development-selected rho and eta",
            outputs_sha256={n: digest(folder / n) for n in ("utilities.csv", "winners.csv")},
        )
        save_json(folder / "summary.json", summary)
    return summary
