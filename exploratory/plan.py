"""Fit on development data and select exploratory purchases from masked inputs."""

import argparse
import gzip
from collections import defaultdict
from pathlib import Path
from time import perf_counter
from types import SimpleNamespace

import numpy as np

from kinase_study.baseline import model_rows
from kinase_study.calibrate import GRID, choose, hidden_pairs, pair_losses, quartile_queries
from kinase_study.covariance import condition, kernels
from kinase_study.development import development_strengths
from kinase_study.locked_choices import fixed
from kinase_study.model_data import observation_key
from kinase_study.primary_policies import primary
from kinase_study.probe_search import site_model
from kinase_study.purchase_pipeline import canonical, cell, checksum, site_plan
from kinase_study.storage import save_json
from kinase_study.test_reveal import load_commitment, load_gzip

from .encode import FOLDER, resources
from .projection import catalytic, feature_kernel, fit_head, inputs

INVENTORY = FOLDER.parent / "inventory"


def dump(path, obj):
    path.write_bytes(gzip.compress(canonical(obj), mtime=0))


def matrices(rows, embeddings, smiles, *, donor=None, shuffle=False):
    return tuple(
        map(
            np.stack,
            zip(
                *(
                    inputs(
                        smiles[r["ligand_key"]],
                        embeddings[donor or r["site"]],
                        r["shuffled_weighted"] if shuffle else r["weighted"],
                    )
                    for r in rows
                )
            ),
        )
    )


def branches(base, matrices_, head):
    combined = (sum(base) + feature_kernel(*matrices_, head)) / 4
    return (combined,) * 3


def calibrate(rows, labels, model, heads, embeddings, smiles):
    groups = defaultdict(list)
    for r in rows:
        if r["partition"] == "development":
            groups[r["site"]].append(r)
    errors = defaultdict(list)
    for site, rr in sorted(groups.items()):
        g = rr[0]["gene"]
        t = [i for i, r in enumerate(rr) if r["panel"] == "B" and r["shortlisted"] == "1"]
        if len(t) != 6 or g in heads[g]["genes"]:
            raise ValueError("Invalid kinase-held-out calibration")
        q = {p: quartile_queries(rr, p) for p in ("A", "B")}
        obs = {p: [float(labels[observation_key(rr[i])]) for i in idx] for p, idx in q.items()}
        truth = [labels[observation_key(rr[i])] for i in t]
        br = branches(kernels(rr), matrices(rr, embeddings, smiles), heads[g])
        for rho, eta in GRID:
            m = site_model(rr, model["outer_fold_models"][g], rho, eta, branches=br)
            for p, idx in q.items():
                mu, cov = condition(m, t, idx, obs[p])
                errors[rho, eta, g, p].extend(
                    v for v, _ in pair_losses(mu, cov, truth, hidden_pairs(t, idx))
                )
    genes = sorted(model["outer_fold_models"])
    scores = [
        dict(
            rho=r,
            eta=e,
            brier=float(np.mean([np.mean(errors[r, e, g, p]) for g in genes for p in ("A", "B")])),
        )
        for r, e in GRID
    ]
    return dict(selected=choose(scores), grid=scores, held_out_genes=genes)


def donors(sites):
    groups = defaultdict(list)
    for s in sorted(sites):
        groups[s.split(":")[0]].append(s)
    return {s: group[(i + 1) % len(group)] for group in groups.values() for i, s in enumerate(group)}


def run(root, masked_path, scratch):
    start = perf_counter()
    scratch.mkdir(exist_ok=True, parents=True)
    masked, locked = load_commitment(masked_path, INVENTORY / "test-action-commitment.json.gz")
    encoded = load_gzip(FOLDER / "embeddings.json.gz")["sites"]
    embeddings = {k: np.array(v["delta"]) for k, v in encoded.items()}
    rows = model_rows(root)
    if {r["site"] for r in rows} != set(encoded) or any(
        encoded[r["site"]]["partition"] != r["partition"] for r in rows
    ):
        raise ValueError("Embedding roster mismatch")
    smiles = {}
    for r in rows:
        if smiles.setdefault(r["ligand_key"], r["parent_smiles"]) != r["parent_smiles"]:
            raise ValueError("Conflicting parent SMILES for a ligand")
    records, coverage = catalytic(root, rows)
    genes = sorted(masked["primary"]["outer_fold_models"])
    # Train every projection before paired calibration. Identical training sets reuse an identical fit.
    fits, cache = {}, {}
    masks = {"main": []} | {k: v["excluded_scaffolds"] for k, v in masked["scaffold_models"].items()}
    for key, excluded in masks.items():
        fits[key] = {}
        for gene in [None, *genes]:
            keep = tuple(
                i for i, r in enumerate(records) if r["scaffold"] not in excluded and r["gene"] != gene
            )
            if keep not in cache:
                cache[keep] = fit_head(records, embeddings, gene, excluded)
            fits[key][gene or "all"] = cache[keep] | dict(
                excluded_gene=gene, excluded_scaffolds=excluded
            )
    dump(FOLDER / "projections.json.gz", fits)
    train = fits["main"]["all"]
    targets = [s["rows"][i] for s in masked["sites"].values() for i in s["targets"]]
    test_sites = set(masked["sites"])
    audit = dict(
        coverage,
        train_rows=len(records),
        train_sites=len(train["site_counts"]),
        train_genes=train["genes"],
        train_ligands=train["distinct_ligands"],
        fitted_parameters=train["parameters"],
        training_with_contacts=sum(bool(r["weighted"]) for r in records),
        test_genes_in_catalytic_fit=sorted(set(train["genes"]) & {r["gene"] for r in targets}),
        test_sites_in_catalytic_fit=sorted(set(train["site_counts"]) & test_sites),
        test_residues_in_catalytic_fit=sorted(
            {s[:-1] for s in train["site_counts"]} & {s[:-1] for s in test_sites}
        ),
        target_ligands=len({r["ligand_key"] for r in targets}),
        target_ligands_in_fit=len(
            {r["ligand_key"] for r in targets} & {r["ligand_key"] for r in records}
        ),
        target_scaffolds=len({r["scaffold"] for r in targets if r["scaffold"]}),
        target_scaffolds_in_fit=len(
            {r["scaffold"] for r in targets if r["scaffold"]} & {r["scaffold"] for r in records}
        ),
        target_rows=len(targets),
        target_rows_with_contacts=sum(bool(r["weighted"]) for r in targets),
        distinct_projection_fits=len(cache),
        projection_sha256=checksum(fits),
    )
    if audit["test_residues_in_catalytic_fit"]:
        raise ValueError("Held-out residue in fit")
    cal = calibrate(
        rows,
        development_strengths(root, rows, exact=True),
        masked["primary"],
        fits["main"],
        embeddings,
        smiles,
    )
    rho, eta = (cal["selected"][k] for k in ("rho", "eta"))
    donor = donors(masked["sites"])
    plans, gates = defaultdict(dict), defaultdict(dict)
    for site, spec in sorted(masked["sites"].items()):
        rr, t = spec["rows"], spec["targets"]
        ids = [r["compound"] for r in rr]
        menus = {p: [i for i, r in enumerate(rr) if r["panel"] == p] for p in ("A", "B")}
        lookup = {tuple(cell(r)): i for i, r in enumerate(rr)}
        for variant in ("esm", "permuted", "shuffled", "scaffold"):
            key = spec["scaffold_model"] if variant == "scaffold" else "main"
            fit = masked["primary"] if key == "main" else masked["scaffold_models"][key]
            heads = fits[key]
            mats = matrices(
                rr,
                embeddings,
                smiles,
                donor=donor[site] if variant == "permuted" else site,
                shuffle=variant == "shuffled",
            )
            base = [np.asarray(k) for k in spec["branches"]]
            if variant == "shuffled":
                base[2] = np.asarray(spec["shuffled_contact"])

            def prior(params, group):
                return site_model(rr, params, rho, eta, branches=branches(base, mats, heads[group]))

            m = prior(fit, "all")
            refits = {g: prior(f, g) for g, f in fit["outer_fold_models"].items()}
            a, b, gated, gaps, reason, _ = primary(m, refits, t, menus, ids)
            actions = {"best_a": a, "optimized_b": b, "gated": gated}
            for name in ("optimized_b", "best_a"):
                archived = locked["policies"]["main/" + name][site]
                q = tuple(lookup[tuple(c)] for c in archived["purchases"])
                actions["fixed_" + name] = fixed(SimpleNamespace(model=m), t, archived["screen"], q)
            case = SimpleNamespace(rows=rr, ids=ids, model=m)
            for name, action in actions.items():
                plans[variant + "/" + name][site] = site_plan(case, t, menus, action)
            gates[variant][site] = dict(
                screen=gated.screen,
                reason=reason,
                expected_a_minus_b=a.utility - b.utility,
                refit_a_minus_b=gaps,
            )
    plans["registered_replay"] = locked["policies"]["main/optimized_b"]
    dump(scratch / "plans.json.gz", plans)
    report = dict(
        audit=audit,
        calibration=cal,
        permutation=donor,
        gates=gates,
        plans_sha256=checksum(plans),
        contact_profiles_changed=sum(
            r["weighted"] != r["shuffled_weighted"] for s in masked["sites"].values() for r in s["rows"]
        ),
    )
    save_json(FOLDER / "fit-audit.json", report)
    save_json(FOLDER / "planning-resources.json", resources(start))
    print("Catalytic rows", len(records), "selected", cal["selected"], "policies", len(plans))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("data", "masked", "scratch"):
        p.add_argument(arg, type=Path)
    a = p.parse_args()
    run(a.data, a.masked, a.scratch)
