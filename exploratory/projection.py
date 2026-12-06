"""Catalytic-only supervision for the exploratory rank-four feature kernel."""

from collections import Counter, defaultdict
from functools import lru_cache

import numpy as np
from openpyxl import load_workbook
from openpyxl.utils.cell import coordinate_to_tuple
from scipy.optimize import minimize

from kinase_study.kirhub import drug_key
from kinase_study.shortlists import features
from kinase_study.storage import current, number, read_rows, source

SEED = 4062
RANK = 4
PENALTY = 0.005
_rng = np.random.default_rng(SEED)
LIGAND_MAP = _rng.normal(size=(2048, 32)) / np.sqrt(32)
SEQUENCE_MAP = _rng.normal(size=(320, 24)) / np.sqrt(24)


def unit(x):
    length = np.linalg.norm(x)
    return x / length if length else x


@lru_cache(maxsize=4096)
def ligand(smiles):
    fp = features(smiles)[0]
    on = list(fp.GetOnBits())
    if not on:
        raise ValueError("Empty fingerprint")
    return np.r_[LIGAND_MAP[on].sum(axis=0) / np.sqrt(len(on)), 1.0]


@lru_cache(maxsize=4096)
def contact(profile):
    if profile and (len(profile) != 85 or set(profile) - set("012")):
        raise ValueError("Invalid contact profile")
    return unit(np.array(list(profile), dtype=float)) if profile else np.zeros(85)


def inputs(smiles, delta, profile):
    return ligand(smiles), np.r_[unit(delta) @ SEQUENCE_MAP, contact(profile), float(not profile), 1.0]


def catalytic(root, rows):
    dev = {r["site"] for r in rows if r["partition"] == "development"}
    forbidden = {(r["gene"], int(r["position"])) for r in rows if r["partition"] == "test"}
    if any((s.split(":")[0], int(s.split(":")[1][1:-1])) in forbidden for s in dev):
        raise ValueError("Development/test residue overlap")
    identities = defaultdict(set)
    for r in read_rows(current(root, "chemistry") / "identities.csv"):
        for alias in r["name"].split(";"):
            if alias.strip():
                identities[drug_key(alias)].add(
                    (r["full"], r["parent_smiles"]) if r["status"] == "valid" else None
                )
    profiles = defaultdict(set)
    for r in rows:
        if r["partition"] == "development" and r["weighted"]:
            profiles[r["site"], r["ligand_key"]].add(r["weighted"])
    candidates = defaultdict(set)
    coverage = Counter()
    for r in read_rows(current(root, "kirhub") / "evidence.csv"):
        site = r["gene"] + ":" + r["mutation"]
        if site not in dev:
            continue
        coverage["development_evidence_rows"] += 1
        matches = identities.get(drug_key(r["drug"]), set())
        if len(matches) != 1 or None in matches:
            coverage["unresolved_name_rows"] += 1
            continue
        key, smiles = next(iter(matches))
        candidates[site, key, smiles].add((r["wt_cell"], r["mutant_cell"]))
    records = []
    needed = defaultdict(set)
    for (site, key, smiles), pairs in sorted(candidates.items()):
        if len(pairs) != 1:
            coverage["ambiguous_assay_pairs"] += 1
            continue
        coordinates = next(iter(pairs))
        choices = profiles[site, key]
        if len(choices) > 1:
            raise ValueError("Conflicting contact profiles")
        records.append(
            dict(
                site=site,
                gene=site.split(":")[0],
                ligand_key=key,
                smiles=smiles,
                scaffold=features(smiles)[1],
                weighted=next(iter(choices), ""),
                cells=coordinates,
            )
        )
        for cell in coordinates:
            sheet, key = cell.split("!")
            needed[sheet].add(coordinate_to_tuple(key))
    book = load_workbook(source(root, "kirhub.xlsx"), read_only=True, data_only=True)
    values = {}
    try:
        for sheet, coords in needed.items():
            for cells in book[sheet].iter_rows():
                for cell in cells:
                    if (getattr(cell, "row", 0), getattr(cell, "column", 0)) in coords:
                        value = number(cell.value)
                        if value is None:
                            raise ValueError(f"Invalid catalytic activity in {sheet}!{cell.coordinate}")
                        values[sheet + "!" + cell.coordinate] = value
    finally:
        book.close()
    for r in records:
        a, b = r.pop("cells")
        r["response"] = (values[a] - values[b]) / 100
    if not records:
        raise ValueError("No eligible catalytic training rows")
    return records, dict(coverage)


def fit_head(records, embeddings, exclude_gene=None, excluded_scaffolds=()):
    train = [
        r for r in records if r["gene"] != exclude_gene and r["scaffold"] not in excluded_scaffolds
    ]
    site_counts = Counter(r["site"] for r in train)
    w = np.array([1 / site_counts[r["site"]] for r in train]) / len(site_counts)
    y = np.array([r["response"] for r in train])
    center = w @ y
    scale = np.sqrt(w @ ((y - center) ** 2))
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError("Degenerate catalytic training set")
    y = (y - center) / scale
    lig, pocket = map(
        np.stack, zip(*(inputs(r["smiles"], embeddings[r["site"]], r["weighted"]) for r in train))
    )
    split = lig.shape[1] * RANK

    def loss(flat):
        u, v = flat[:split].reshape(-1, RANK), flat[split:].reshape(-1, RANK)
        a, b = lig @ u, pocket @ v
        error = (a * b).sum(axis=1) - y
        d = (2 * w * error)[:, None]
        grad = np.r_[(lig.T @ (d * b)).ravel(), (pocket.T @ (d * a)).ravel()]
        return w @ (error**2) + PENALTY * (flat @ flat), grad + 2 * PENALTY * flat

    n = split + pocket.shape[1] * RANK
    init = np.random.default_rng(SEED + 1).normal(0, 0.05, n)
    sol = minimize(
        loss, init, jac=True, method="L-BFGS-B", options=dict(maxiter=2000, ftol=1e-10, gtol=1e-6)
    )
    if not sol.success or not np.isfinite(sol.fun):
        raise ValueError(f"Catalytic fit failed: {sol.message}")
    return dict(
        u=sol.x[:split].reshape(-1, RANK).tolist(),
        v=sol.x[split:].reshape(-1, RANK).tolist(),
        train_rows=len(train),
        site_counts=dict(site_counts),
        genes=sorted({r["gene"] for r in train}),
        distinct_ligands=len({r["ligand_key"] for r in train}),
        parameters=n,
        iterations=int(sol.nit),
        objective=float(sol.fun),
        excluded_gene=exclude_gene,
        excluded_scaffolds=sorted(excluded_scaffolds),
    )


def feature_kernel(lig, pocket, head):
    z = (lig @ head["u"]) * (pocket @ head["v"])
    norm = np.linalg.norm(z, axis=1, keepdims=True)
    z = np.divide(z, norm, out=np.zeros_like(z), where=norm > 0)
    k = z @ z.T
    np.fill_diagonal(k, 1.0)
    return k
