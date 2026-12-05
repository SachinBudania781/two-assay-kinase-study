"""Screen-specific site-balanced ridge and WT-only reference in native strength units."""

from collections import Counter
import json
import numpy as np
from .development import development_labels
from .model_data import observation_key, observations
from .storage import current, digest, read_rows, save_json, stage, table

AMINO = "ARNDCQEGHILKMFPSTWYV"
# AAindex GRAR740103 (Grantham) and KYTJ820101 (Kyte–Doolittle), in the order above.
VOLUME = dict(
    zip(AMINO, [31, 124, 56, 54, 55, 83, 85, 3, 96, 111, 111, 119, 105, 132, 32.5, 32, 61, 170, 136, 84])
)
HYDRO = dict(
    zip(
        AMINO,
        [
            1.8,
            -4.5,
            -3.5,
            -3.5,
            2.5,
            -3.5,
            -3.5,
            -0.4,
            -3.2,
            4.5,
            3.8,
            -3.9,
            1.9,
            2.8,
            -1.6,
            -0.8,
            -0.7,
            -0.9,
            -1.3,
            4.2,
        ],
    )
)
CHARGE = {a: int(a in "KR") - int(a in "DE") for a in AMINO}
CONTINUOUS = ["wt", "rank", "delta_charge", "delta_volume", "delta_hydropathy"]
PENALTY = 0.1


def model_rows(root):
    rows = observations(root)
    folder = current(root, "features")
    path = folder / "features.csv"
    if digest(path) != json.loads((folder / "summary.json").read_text())["features_sha256"]:
        raise ValueError("Features changed")
    feats = {observation_key(r): r for r in read_rows(path)}
    if set(feats) != {observation_key(r) for r in rows}:
        raise ValueError("Feature roster differs from frozen observations")
    for r in rows:
        f = feats[observation_key(r)]
        if (f["ligand_key"], f["partition"], f["ref"], f["alt"]) != (
            r["ligand_key"],
            r["partition"],
            r["ref"],
            r["alt"],
        ):
            raise ValueError("Annotation identity mismatch")
        r.update(
            location=f["location"],
            direct=float(f["direct"]) if f["direct"] != "" else None,
            weighted=f["weighted"],
        )
        for field, v in zip(CONTINUOUS[2:], (CHARGE, VOLUME, HYDRO)):
            r[field] = v[r["alt"]] - v[r["ref"]] if r["alt"] in v and r["ref"] in v else None
    return rows


def site_weights(rows):
    n = Counter(r["site"] for r in rows)
    return np.array([1 / (len(n) * n[r["site"]]) for r in rows])


def design(rows, params):
    vals = np.array([[np.nan if r[k] is None else r[k] for k in CONTINUOUS] for r in rows])
    missing = np.isnan(vals)
    z = np.where(missing, 0, (vals - np.array(params["center"])) / np.array(params["spread"]))
    direct = np.array([[0 if r["direct"] is None else r["direct"], r["direct"] is None] for r in rows])
    cats = params["locations"]
    onehot = np.zeros((len(rows), len(cats)))
    for i, r in enumerate(rows):
        onehot[i, cats.index(r["location"]) if r["location"] in cats else cats.index("unknown")] = 1
    return np.column_stack((np.ones(len(rows)), z, missing, direct, onehot))


def fit(rows, y):
    if not rows or any(r["partition"] != "development" for r in rows):
        raise ValueError("Ridge requires development rows only")
    w = site_weights(rows)
    center = []
    spread = []
    for k in CONTINUOUS:
        valid = np.array([r[k] is not None for r in rows])
        vals = np.array([r[k] for r in rows if r[k] is not None], dtype=float)
        avg = float(np.average(vals, weights=w[valid])) if len(vals) else 0.0
        sd = float(np.sqrt(np.average((vals - avg) ** 2, weights=w[valid]))) if len(vals) else 0.0
        center.append(avg)
        spread.append(sd if sd > 1e-12 else 1.0)
    cats = sorted({r["location"] for r in rows} | {"unknown"})
    params = dict(
        center=center,
        spread=spread,
        locations=cats,
        columns=[
            "intercept",
            *CONTINUOUS,
            *[k + "_missing" for k in CONTINUOUS],
            "direct",
            "direct_missing",
            *["location=" + c for c in cats],
        ],
        genes=sorted({r["gene"] for r in rows}),
        penalty=PENALTY,
    )
    X = design(rows, params)
    penalty = np.eye(X.shape[1]) * PENALTY
    penalty[0, 0] = 0
    params["coef"] = np.linalg.solve(X.T @ (w[:, None] * X) + penalty, X.T @ (w * np.asarray(y))).tolist()
    return params


def predict(rows, params):
    return design(rows, params) @ np.asarray(params["coef"])


def train_screen(rows, labels):
    train = [r for r in rows if r["partition"] == "development"]
    y = np.array([labels[observation_key(r)] for r in train])
    params = fit(train, y)
    holdout = np.zeros(len(train))
    for gene in params["genes"]:
        mask = np.array([r["gene"] == gene for r in train])
        inside = [r for r, keep in zip(train, mask) if not keep]
        outside = [r for r, keep in zip(train, mask) if keep]
        fold = fit(inside, y[~mask])
        holdout[mask] = predict(outside, fold)
    w = site_weights(train)
    resid = y - holdout
    scale = np.array([r["scale"] for r in train])
    sd = float(np.sqrt(np.average((resid - np.average(resid, weights=w)) ** 2, weights=w)))
    metrics = dict(
        development_rows=len(train),
        development_sites=len({r["site"] for r in train}),
        held_out_genes=len(params["genes"]),
        wt_rmse_native=float(np.sqrt(np.average((y * scale) ** 2, weights=w))),
        ridge_rmse_native=float(np.sqrt(np.average((resid * scale) ** 2, weights=w))),
        wt_rmse_normalized=float(np.sqrt(np.average(y**2, weights=w))),
        ridge_rmse_normalized=float(np.sqrt(np.average(resid**2, weights=w))),
        residual_sd_normalized=max(0.1, sd),
        raw_residual_sd_normalized=sd,
    )
    return params, metrics


def run(root):
    rows = model_rows(root)
    models = {}
    metrics = {}
    with stage(
        root, "baseline", purpose="decode eligible development cells for screen-specific ridge fits"
    ) as (folder, _, counts):
        labels = development_labels(root, rows)
        with table(
            folder / "predictions.csv",
            "site partition panel compound source variant_cell wt scale rank normalized_delta mean_strength",
        ) as out:
            for panel in ("A", "B"):
                rr = [r for r in rows if r["panel"] == panel]
                params, metrics[panel] = train_screen(rr, labels)
                models[panel] = params
                for r, delta in zip(rr, predict(rr, params)):
                    out.writerow(
                        {
                            k: r[k]
                            for k in (
                                "site",
                                "partition",
                                "panel",
                                "compound",
                                "source",
                                "variant_cell",
                                "wt",
                                "scale",
                                "rank",
                            )
                        }
                        | dict(
                            normalized_delta=float(delta), mean_strength=r["wt"] + r["scale"] * float(delta)
                        )
                    )
        (folder / "models.json").write_text(
            json.dumps(models, indent=2, sort_keys=True) + "\n", encoding="utf-8", newline="\n"
        )
        counts.update(development_responses=len(labels), prediction_rows=len(rows), test_responses_decoded=0)
        summary = dict(
            counts=dict(counts),
            screen_metrics=metrics,
            model_sha256=digest(folder / "models.json"),
            feature_sha256=digest(current(root, "features") / "features.csv"),
            predictions_sha256=digest(folder / "predictions.csv"),
        )
        save_json(folder / "summary.json", summary)
    return summary
