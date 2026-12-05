"""Build an outcome-masked input bundle before any test purchase is selected."""

from collections import defaultdict
import gzip
import json
from pathlib import Path
import random


from .baseline import model_rows
from .calibrate import fit_screens, fitted_parameters
from .covariance import kernels
from .development import development_strengths
from .informer import activity, fit_binary_profiles
from .model_data import frozen, observation_key
from .probe_search import INVENTORY, load_model
from .purchase_pipeline import canonical, checksum
from .shortlists import features
from .storage import read_rows

SHUFFLE_SEED = 241230


def prepare(root):
    rows = model_rows(root)
    main, model_sha = load_model(root)
    dev = [r for r in rows if r["partition"] == "development"]
    test = [dict(r) for r in rows if r["partition"] == "test"]
    values = development_strengths(root, rows, exact=True)
    if set(values) != {observation_key(r) for r in dev}:
        raise ValueError("Development extraction mismatch")
    labels = {
        observation_key(r): (float(values[observation_key(r)]) - r["wt"]) / r["scale"]
        for r in dev
    }
    by_site = defaultdict(list)
    for r in test:
        by_site[r["site"]].append(r)
    catalog = defaultdict(list)
    for r in read_rows(frozen(root) / "shortlists.csv"):
        if r["scope"] == "catalog" and r["partition"] == "test":
            catalog[r["site"]].append(r["compound"])
    binary_ids = sorted({r["compound"] for r in test if r["panel"] == "B"})
    dev_sites = sorted({r["site"] for r in dev})
    binary = [
        [activity(values.get((s, "B", cid))) for cid in binary_ids] for s in dev_sites
    ]
    profiles = fit_binary_profiles(binary)
    disjoint_bytes = gzip.decompress(
        (INVENTORY / "gene-disjoint-model.json.gz").read_bytes()
    )
    import hashlib

    expected = json.loads((INVENTORY / "development-audit-summary.json").read_text())[
        "gene_disjoint"
    ]["outputs_sha256"]["model.json"]
    if hashlib.sha256(disjoint_bytes).hexdigest() != expected:
        raise ValueError("Gene-disjoint model mismatch")
    scaffold = {r["parent_smiles"]: features(r["parent_smiles"])[1] for r in dev + test}
    # Shuffle observed contacts within screen, kinase and WT-rank quartile. Keep missing flags in place.
    bins = defaultdict(list)
    for r in test:
        r["scaffold"] = scaffold[r["parent_smiles"]]
        r["shuffled_weighted"] = r["weighted"]
        if r["weighted"]:
            bins[r["gene"], r["panel"], min(3, int(4 * r["rank"]))].append(r)
    rng = random.Random(SHUFFLE_SEED)
    for _, group in sorted(bins.items()):
        weights = [r["weighted"] for r in group]
        rng.shuffle(weights)
        for r, weight in zip(group, weights):
            r["shuffled_weighted"] = weight

    sites = {}
    scaffold_models = {}
    for site, group in sorted(by_site.items()):
        targets = [
            i
            for i, r in enumerate(group)
            if r["panel"] == "B" and r["shortlisted"] == "1"
        ]
        cat = [
            i
            for i, r in enumerate(group)
            if r["panel"] == "B" and r["compound"] in catalog[site]
        ]
        if len(targets) != 6 or len(cat) != 6:
            raise ValueError("Target set mismatch")
        held = sorted({group[i]["scaffold"] for i in targets if group[i]["scaffold"]})
        key = checksum(held)
        if key not in scaffold_models:
            subset = [r for r in dev if scaffold[r["parent_smiles"]] not in held]
            genes = sorted({r["gene"] for r in subset})
            if (
                min(
                    len({r["gene"] for r in subset if r["panel"] == p})
                    for p in ("A", "B")
                )
                < 3
            ):
                raise ValueError("Insufficient scaffold-excluded development genes")
            scaffold_models[key] = dict(
                fitted_parameters(fit_screens(subset, labels)),
                outer_fold_models={
                    g: fitted_parameters(
                        fit_screens([r for r in subset if r["gene"] != g], labels)
                    )
                    for g in genes
                },
                rho=main["rho"],
                eta=main["eta"],
                excluded_scaffolds=held,
            )
        branches = kernels(group)
        shuffled = kernels([dict(r, weighted=r["shuffled_weighted"]) for r in group])[2]
        sites[site] = dict(
            rows=[{k: v for k, v in r.items() if k != "parent_smiles"} for r in group],
            targets=targets,
            catalog=cat,
            branches=[v.tolist() for v in branches],
            shuffled_contact=shuffled.tolist(),
            scaffold_model=key,
        )
    return dict(
        version=1,
        primary=main,
        original_model_sha256=model_sha,
        disjoint=json.loads(disjoint_bytes),
        scaffold_models=scaffold_models,
        sites=sites,
        binary_compounds=binary_ids,
        binary_profiles=profiles.tolist(),
    )


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    data = canonical(prepare(args.data))
    args.output.write_bytes(gzip.compress(data, mtime=0))
    print(checksum(json.loads(data)))
