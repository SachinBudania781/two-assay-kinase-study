"""Read the verified primary cohort, with one row per distinct purchasable archived cell."""

from collections import defaultdict
import json
from pathlib import Path

import numpy as np
from rdkit import Chem
from .storage import current, digest, read_rows

PUBLISHED = Path(__file__).resolve().parents[1] / "inventory/verification-summary.json"


def frozen(root):
    expected = json.loads(PUBLISHED.read_text())["frozen_sha256"]
    folder = current(root, "shortlists")
    for name, sha in expected.items():
        if digest(folder / name) != sha:
            raise ValueError(f"Frozen cohort changed: {name}")
    return folder


def midranks(values):
    x = np.asarray(values, dtype=float)
    if len(x) == 1:
        return np.array([0.5])
    return np.array(
        [(np.count_nonzero(x < v) + (np.count_nonzero(x == v) - 1) / 2) / (len(x) - 1) for v in x]
    )


def observations(root):
    folder = frozen(root)
    ids = {
        (r["panel"], r["compound"], r["salt"]): r
        for r in read_rows(current(root, "chemistry") / "identities.csv")
        if r["status"] == "valid"
    }
    groups = defaultdict(list)
    seen = set()
    for r in read_rows(folder / "manifest.csv"):
        if r["scope"] != "measured" or r["purchase"] != "eligible":
            continue
        key = (r["source"], r["variant_cell"])
        if key in seen:
            raise ValueError("Nonunique archived cell in primary cohort")
        seen.add(key)
        ident = ids[r["panel"], r["compound"], r["salt"]]
        smi = ident["parent_smiles"]
        obs = {
            k: r[k]
            for k in (
                "site",
                "panel",
                "partition",
                "compound",
                "gene",
                "ref",
                "alt",
                "position",
                "source",
                "variant_cell",
                "full",
                "shortlisted",
            )
        }
        obs.update(
            wt=100 - float(r["wt_native"]),
            parent_smiles=smi,
            ligand_key=Chem.MolToInchiKey(Chem.MolFromSmiles(smi)),
        )
        groups[r["site"], r["panel"]].append(obs)
    result = []
    for key, items in sorted(groups.items()):
        items.sort(key=lambda r: r["compound"])
        wt = [r["wt"] for r in items]
        scale = max(10.0, float(np.subtract(*np.percentile(wt, [75, 25], method="linear"))))
        for r, rank in zip(items, midranks(wt)):
            result.append(r | dict(scale=scale, rank=float(rank)))
    return result


def observation_key(r):
    return r["site"], r["panel"], r["compound"]
