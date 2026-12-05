"""Construct a joint prior and condition on up to two readings in native strength units."""

from collections import defaultdict
from dataclasses import dataclass
import json

import numpy as np
from rdkit import DataStructs

from .baseline import model_rows
from .development import development_strengths
from .model_data import observation_key
from .shortlists import features as chemical_features
from .storage import current, digest, read_rows, save_json, stage, table


def kernels(rows):
    """Rows are distinct archived cells at one site; missing profiles share no contact signal."""
    if (
        not rows
        or len({r["site"] for r in rows}) != 1
        or len({observation_key(r) for r in rows}) != len(rows)
    ):
        raise ValueError("Expected distinct observations at one site")
    fps = [chemical_features(r["parent_smiles"])[0] for r in rows]
    chem = np.array([DataStructs.BulkTanimotoSimilarity(fp, fps) for fp in fps])
    ranks = np.array([r["rank"] for r in rows])
    rank = np.exp(-0.5 * ((ranks[:, None] - ranks) / 0.20) ** 2)
    vectors = np.zeros((len(rows), 85))
    for i, r in enumerate(rows):
        digits = r["weighted"]
        if digits:
            if len(digits) != 85 or set(digits) - set("012"):
                raise ValueError("Invalid contact profile")
            values = np.array([int(x) for x in digits])
            norm = np.linalg.norm(values)
            if norm:
                vectors[i] = values / norm
    contact = vectors @ vectors.T
    # A zero or absent profile has no direction; give this row its own orthogonal unit coordinate.
    np.fill_diagonal(contact, 1.0)
    return chem, rank, contact


@dataclass
class Prior:
    mean: np.ndarray
    latent: np.ndarray
    noise: np.ndarray

    def block(self, left, right, *, independent=False):
        block = self.latent[np.ix_(left, right)]
        if not independent:
            block = block + (left[:, None] == right) * self.noise[right]
        return block


def prior(rows, means, residual_sd, rho, eta, *, branches=None, drop_contact=False, rank_only=False):
    if not (0 <= rho <= 1 and 0 <= eta <= 1):
        raise ValueError("Variance fractions must be in [0,1]")
    chem, rank, contact = kernels(rows) if branches is None else branches
    if rank_only:
        signal = rank
    else:
        signal = (chem + rank) / 2 if drop_contact else (chem + rank + contact) / 3
    panels = np.array([r["panel"] for r in rows])
    screen = np.where(panels[:, None] == panels, 1.0, rho)
    native_sd = np.array([max(0.1, residual_sd[r["panel"]]) * r["scale"] for r in rows])
    mean = np.asarray(means, dtype=float)
    if mean.shape != (len(rows),) or not np.all(np.isfinite(mean)) or not np.all(np.isfinite(native_sd)):
        raise ValueError("Invalid prior scales or means")
    return Prior(mean, (1 - eta) * signal * screen * np.outer(native_sd, native_sd), eta * native_sd**2)


def condition(model, targets, queries, readings, *, independent_repeat=False):
    """Return posterior mean and covariance on target cells. None/NaN means unobserved."""
    t = np.asarray(targets, dtype=int)
    q = np.asarray(queries, dtype=int)
    y = np.asarray(readings, dtype=float)
    repeat = np.broadcast_to(np.asarray(independent_repeat, dtype=bool), q.shape)
    if (
        t.ndim != 1
        or q.ndim != 1
        or q.shape != y.shape
        or len(q) > 2
        or len(set(q[~repeat])) != len(q[~repeat])
        or np.any(q < 0)
        or np.any(q >= len(model.mean))
        or np.any(t < 0)
        or np.any(t >= len(model.mean))
        or np.any(np.isinf(y))
    ):
        raise ValueError("Invalid query or target cells")
    available = ~np.isnan(y)
    q = q[available]
    y = y[available]
    repeat = repeat[available]
    cov = model.block(t, t)
    if not len(q):
        return model.mean[t].copy(), cov
    cross = model.block(t, q, independent=True) + (t[:, None] == q) * ~repeat * model.noise[q]
    observed = model.block(q, q, independent=True) + np.diag(model.noise[q])
    delta = y - model.mean[q]
    rhs = np.column_stack((delta, cross.T))
    eigen, vectors = np.linalg.eigh(observed)
    tol = np.finfo(float).eps * max(1.0, abs(eigen[-1])) * len(q) * 8
    if eigen[0] < -tol:
        raise ValueError("Indefinite query covariance")
    if eigen[0] > tol:
        solved = np.linalg.solve(observed, rhs)
    else:
        positive = eigen > tol
        if not np.allclose(vectors[:, ~positive].T @ delta, 0, rtol=0, atol=np.sqrt(tol)):
            raise ValueError("Observations inconsistent with singular covariance")
        basis = vectors[:, positive]
        solved = basis @ ((basis.T @ rhs) / eigen[positive, None])
    posterior = cov - cross @ solved[:, 1:]
    mean = model.mean[t] + cross @ solved[:, 0]
    posterior = (posterior + posterior.T) / 2
    # A known archived value is exact, including in display ties at machine precision.
    for cell, value in zip(q[~repeat], y[~repeat]):
        known = t == cell
        mean[known] = value
        posterior[known, :] = 0.0
        posterior[:, known] = 0.0
    return mean, posterior


def display_order(means, ids):
    return sorted(range(len(ids)), key=lambda i: (-means[i], ids[i]))


def verification_queries(rows):
    # Fixed ID order exercises each screen without selecting or evaluating an acquisition policy.
    a = sorted((i for i, r in enumerate(rows) if r["panel"] == "A"), key=lambda i: rows[i]["compound"])
    b = sorted(
        (i for i, r in enumerate(rows) if r["panel"] == "B" and r["shortlisted"] == "1"),
        key=lambda i: rows[i]["compound"],
    )
    if len(a) < 2 or len(b) != 6:
        raise ValueError("Frozen menu size changed")
    return a[:2], b[:2], b


def check_matrix(model, scale):
    cells = np.arange(len(model.mean))
    matrix = model.block(cells, cells)
    if not np.allclose(matrix, matrix.T) or not np.allclose(matrix.diagonal(), scale**2):
        raise ValueError("Covariance symmetry or diagonal failure")
    minimum = float(np.linalg.eigvalsh(matrix)[0])
    if minimum < -1e-8:
        raise ValueError("Negative covariance eigenvalue")
    return minimum


def run(root):
    rows = model_rows(root)
    folder = current(root, "baseline")
    summary = json.loads((folder / "summary.json").read_text())
    if summary["feature_sha256"] != digest(current(root, "features") / "features.csv") or summary[
        "predictions_sha256"
    ] != digest(folder / "predictions.csv"):
        raise ValueError("Prior inputs differ from the fitted baseline")
    means = {observation_key(r): float(r["mean_strength"]) for r in read_rows(folder / "predictions.csv")}
    if means.keys() != {observation_key(r) for r in rows}:
        raise ValueError("Prior roster changed")
    sd = {p: v["residual_sd_normalized"] for p, v in summary["screen_metrics"].items()}
    groups = defaultdict(list)
    for r in rows:
        groups[r["site"]].append(r)
    requested = set()
    for rr in groups.values():
        if rr[0]["partition"] == "development":
            a, b, _ = verification_queries(rr)
            requested.update(observation_key(rr[i]) for i in a + b)
    rho, eta = 0.5, 0.3
    with stage(
        root, "covariance", purpose="fixed-parameter prior checks and development-only conditioning"
    ) as (out, vault, counts):
        labels = development_strengths(root, rows, requested)
        with (
            table(
                out / "diagnostics.csv",
                "site partition rows targets minimum_eigenvalue minimum_without_contact development_updates",
            ) as log,
            table(
                vault / "development-updates.csv",
                "site query_panel purchase_1 purchase_2 target display_rank mean_strength variance",
            ) as updates_log,
        ):
            for site, rr in groups.items():
                a, b, t = verification_queries(rr)
                branches = kernels(rr)
                m = [means[observation_key(r)] for r in rr]
                scale = np.array([sd[r["panel"]] * r["scale"] for r in rr])
                base = prior(rr, m, sd, rho, eta, branches=branches)
                bare = prior(rr, m, sd, rho, eta, branches=branches, drop_contact=True)
                minimum = check_matrix(base, scale)
                minimum_bare = check_matrix(bare, scale)
                updates = 0
                if rr[0]["partition"] == "development":
                    isolated = prior(rr, m, sd, 0.0, eta, branches=branches)
                    for q in (a, b):
                        y = [labels[observation_key(rr[i])] for i in q]
                        post, cv = condition(base, t, q, y)
                        if (
                            not np.isfinite(post).all()
                            or np.linalg.eigvalsh(cv)[0] < -1e-8
                            or np.linalg.eigvalsh(base.block(np.array(t), np.array(t)) - cv)[0] < -1e-8
                        ):
                            raise ValueError("Invalid target posterior")
                        if q == b:
                            index = [t.index(i) for i in q]
                            if not np.allclose(post[index], y) or not np.allclose(
                                cv[index, :], 0.0, atol=1e-8
                            ):
                                raise ValueError("An archived target did not resolve to its observed value")
                            _, cv_repeat = condition(base, t, q, y, independent_repeat=True)
                            if np.any(cv_repeat.diagonal()[index] <= 0):
                                raise ValueError("Lost independent reading noise")
                        else:
                            post0, cv0 = condition(isolated, t, q, y)
                            if not np.array_equal(post0, np.array(m)[t]) or not np.array_equal(
                                cv0, isolated.block(np.array(t), np.array(t))
                            ):
                                raise ValueError("Cross-screen update at zero correlation")
                        order = display_order(post, [rr[i]["compound"] for i in t])
                        for rank_index, j in enumerate(order, 1):
                            updates_log.writerow(
                                dict(
                                    site=site,
                                    query_panel=rr[q[0]]["panel"],
                                    purchase_1=rr[q[0]]["compound"],
                                    purchase_2=rr[q[1]]["compound"],
                                    target=rr[t[j]]["compound"],
                                    display_rank=rank_index,
                                    mean_strength=float(post[j]),
                                    variance=max(0.0, float(cv[j, j])),
                                )
                            )
                        updates += 1
                log.writerow(
                    dict(
                        site=site,
                        partition=rr[0]["partition"],
                        rows=len(rr),
                        targets=len(t),
                        minimum_eigenvalue=minimum,
                        minimum_without_contact=minimum_bare,
                        development_updates=updates,
                    )
                )
                counts["priors_checked"] += 2
                counts["development_two_reading_checks"] += updates
        counts.update(sites=len(groups), development_readings_decoded=len(labels), test_readings_decoded=0)
        result = dict(
            counts=dict(counts),
            verification_only_parameters=dict(rho=rho, eta=eta),
            residual_sd_normalized=sd,
            diagnostics_sha256=digest(out / "diagnostics.csv"),
            baseline_predictions_sha256=summary["predictions_sha256"],
        )
        save_json(out / "summary.json", result)
    return result
