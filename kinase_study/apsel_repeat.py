"""Apsel within-assay repeatability using the frozen direct-screen purchase rule."""

import argparse
from collections import defaultdict
import csv
import gzip
import io
import json
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from statistics import mean

import numpy as np
from rdkit import Chem

from .apsel_source import SOURCE, URL, store
from .baseline import CHARGE, HYDRO, VOLUME, predict
from .covariance import condition, prior
from .locked_analysis import paired_site
from .model_data import midranks
from .probe_search import search_screen
from .shortlists import features

ROOT = Path(__file__).resolve().parents[1]
INV = ROOT / "inventory"
CHEM = ROOT / "fixtures/apsel-compounds.json"
ACTIONS = INV / "apsel-actions.json"
READ_FILES_SHA256 = {
    1: "e31f0c22e5464d5da38f8badea903079b1e30a8986aba31ccb59d219345a441d",
    2: "152a16438b738e9f44e5a4ca64a7387831090974caa4adfd72f105ea36fc1fca",
}


def load(path):
    return json.loads(path.read_bytes())


def digest(data):
    return sha256(data).hexdigest()


def pinned_inputs():
    model = gzip.decompress((INV / "calibrated-model.json.gz").read_bytes())
    struct = gzip.decompress((INV / "structural-features.csv.gz").read_bytes())
    if (
        digest(model) != load(INV / "calibration-summary.json")["outputs_sha256"]["model.json"]
        or digest(struct) != load(INV / "features-summary.json")["features_sha256"]
    ):
        raise ValueError("Frozen calibration or features changed")
    molecules = load(CHEM)
    keys = [Chem.MolToInchiKey(Chem.MolFromSmiles(m["smiles"])) for m in molecules.values()]
    if keys != [m["key"] for m in molecules.values()] or len(set(keys)) != len(keys):
        raise ValueError("Compound identity mismatch")
    by_site = defaultdict(dict)
    locations, partitions = {}, {}
    for row in csv.DictReader(io.StringIO(struct.decode())):
        site = row["site"]
        previous = by_site[site].setdefault(row["ligand_key"], (row["direct"], row["weighted"]))
        if (
            previous != (row["direct"], row["weighted"])
            or locations.setdefault(site, row["location"]) != row["location"]
            or partitions.setdefault(site, row["partition"]) != row["partition"]
        ):
            raise ValueError("Inconsistent frozen features")
    return (
        json.loads(model),
        molecules,
        by_site,
        locations,
        partitions,
        dict(model=digest(model), structures=digest(struct), molecules=digest(CHEM.read_bytes())),
    )


def site_model(site, entries, fit, molecules, contact, location):
    wt = np.array([w["wt_mean"] for _, w in entries])
    scale = max(10.0, float(np.subtract(*np.percentile(wt, [75, 25]))))
    variant = site.split(":")[1]
    changes = {
        k: tab[variant[-1]] - tab[variant[0]]
        for k, tab in (("delta_charge", CHARGE), ("delta_volume", VOLUME), ("delta_hydropathy", HYDRO))
    }
    rows = []
    for (v, w), rank in zip(entries, midranks(wt)):
        compound = v["compound"]
        mol = molecules[compound]
        direct, weighted = contact.get(mol["key"], ("", ""))
        rows.append(
            dict(
                site=site,
                compound=compound,
                panel="B",
                parent_smiles=mol["smiles"],
                wt=w["wt_mean"],
                scale=scale,
                rank=float(rank),
                location=location,
                direct=float(direct) if direct else None,
                weighted=weighted,
                **changes,
            )
        )
    predicted = wt + scale * predict(rows, fit["means"]["B"])
    return prior(rows, predicted, fit["residual_sd"], fit["rho"], fit["eta"]), rows


def choose(model, ids, targets):
    # The same molecule in two labeled reads shares latent signal; each read has separate noise.
    obs = model.latent + np.diag(model.noise)
    joint = np.block([[obs, model.latent], [model.latent, obs]])
    n = len(ids)
    search = search_screen(np.tile(model.mean, 2), joint, ids * 2, targets, range(n, 2 * n))
    return [int(j - n) for j in search.queries[search.winner]]


def build(mask_path):
    mask = load(mask_path)
    if mask["source_sha256"] != SOURCE:
        raise ValueError("Mask source changed")
    fit, molecules, contact, locations, partitions, hashes = pinned_inputs()
    wt, groups = {}, defaultdict(list)
    for r in mask["rows"]:
        if r["compound"] not in molecules:
            raise ValueError("Unknown source compound")
        if r["variant"]:
            groups[r["label"]].append(r)
        else:
            key = (r["construct"], r["compound"])
            if key in wt:
                raise ValueError("Ambiguous WT reagent")
            wt[key] = r
    coverage, actions, models = {}, {}, {}
    for label, mutants in sorted(groups.items()):
        first = mutants[0]
        native = first["construct"].split()[0] + ":" + first["variant"]
        site = "BRAF:V600E" if native == "BRAF:V599E" else native
        if site in coverage:
            raise ValueError("Ambiguous substitution")
        pairs = [
            (v, wt[v["construct"], v["compound"]]) for v in mutants if (v["construct"], v["compound"]) in wt
        ]
        matched = [(v, w) for v, w in pairs if v["atp_um"] == w["atp_um"]]
        if len({(v["atp_um"], w["atp_um"]) for v, w in pairs}) > 1:
            raise ValueError("Separate mixed ATP conditions explicitly")
        cov = dict(
            native_label=label,
            mutant_drugs=len(mutants),
            wt_matched=len(pairs),
            same_atp=len(matched),
            wt_atp_um=sorted({w["atp_um"] for _, w in pairs}),
            mutant_atp_um=sorted({v["atp_um"] for v in mutants}),
            primary_partition=partitions.get(site),
            status="fewer_than_six",
        )
        coverage[site] = cov
        if len(pairs) < 6:
            continue
        cov["status"] = "matched_atp" if len(matched) >= 6 else "different_wt_atp"
        entries = sorted(matched if len(matched) >= 6 else pairs, key=lambda p: p[0]["compound"])
        ids = [v["compound"] for v, _ in entries]
        targets = sorted(
            range(len(ids)), key=lambda j: (-entries[j][1]["wt_mean"], molecules[ids[j]]["key"], ids[j])
        )[:6]
        model, rows = site_model(
            site, entries, fit, molecules, contact.get(site, {}), locations.get(site, "unknown")
        )
        probes = choose(model, ids, targets)
        actions[site] = dict(
            targets=[ids[j] for j in targets],
            probes=[ids[j] for j in probes],
            menu={v["compound"]: dict(mutant_row=v["row"], wt_row=w["row"]) for v, w in entries},
            location=rows[0]["location"],
            direct_present=sum(r["direct"] is not None for r in rows),
            profile_present=sum(bool(r["weighted"]) for r in rows),
        )
        models[site] = (model, targets, probes)
    key_union = set().union(*(set(values) for values in contact.values()))
    return dict(
        source=URL,
        source_sha256=SOURCE,
        mask_sha256=digest(mask_path.read_bytes()),
        inputs_sha256=hashes,
        inhibitor_um=1,
        read_columns=["Assay 1", "Assay 2"],
        independent_run_ids=None,
        native_rows=len(mask["rows"]),
        coverage=coverage,
        compounds_in_frozen_primary_features=sorted(k for k, m in molecules.items() if m["key"] in key_union),
        actions=actions,
    ), models


def checked_plan(folder):
    plan, models = build(folder / "mask.json")
    if plan != load(ACTIONS):
        raise ValueError("Inputs or purchases differ from the published commitment")
    return plan, models


def column_values(folder, col):
    raw = (folder / f"read-{col}.json").read_bytes()
    if digest(raw) != READ_FILES_SHA256[col]:
        raise ValueError("Read file differs from the pinned Table S2 extraction")
    data = json.loads(raw)
    if data["source_sha256"] != SOURCE or data["column"] != col:
        raise ValueError("Mismatched reading source or column")
    return data["values"]


def values_for(action, ids, column):
    return [int(column[action["menu"][compound]["mutant_row"]]) for compound in ids]


def predictions(folder, col):
    plan, models = checked_plan(folder)
    values = column_values(folder, col)
    predictions_by_site = {}
    for site, action in plan["actions"].items():
        model, targets, q = models[site]
        paid = values_for(action, action["probes"], values)
        post, _ = condition(model, targets, q, paid, independent_repeat=True)
        predictions_by_site[site] = dict(prior=model.mean[targets].tolist(), two_probe=post.tolist())
    return dict(actions_sha256=digest(ACTIONS.read_bytes()), purchase_column=col, sites=predictions_by_site)


def score(folder, frozen):
    plan, _ = checked_plan(folder)
    files = [folder / f"prediction-{i}.json" for i in (1, 2)]
    if [digest(f.read_bytes()) for f in files] != frozen["prediction_files_sha256"]:
        raise ValueError("Prediction freeze changed")
    pred = [load(f) for f in files]
    reads = [column_values(folder, col) for col in (1, 2)]
    results = {}
    for site, action in plan["actions"].items():
        observed = [values_for(action, action["targets"], column) for column in reads]
        result = dict(group=plan["coverage"][site]["status"])
        for j, label in enumerate(("one_to_two", "two_to_one")):
            p = pred[j]
            if (
                p["actions_sha256"] != digest(ACTIONS.read_bytes())
                or p["purchase_column"] != j + 1
                or set(p["sites"]) != set(plan["actions"])
            ):
                raise ValueError("Prediction/action mismatch")
            estimates = p["sites"][site]
            credits = paired_site(estimates["two_probe"], estimates["prior"], observed[1 - j])
            result[label] = dict(two_probe=credits["gated"], no_read=credits["direct"], gain=credits["lower"])
        result["read_concordance"] = paired_site(observed[0], observed[0], observed[1])["gated"]
        result["pairs_tied_on_either_read"] = sum(
            any(x[i] == x[j] for x in observed) for i, j in combinations(range(6), 2)
        )
        results[site] = result
    summary = {}
    chemistry = load(CHEM)
    for group in sorted({r["group"] for r in results.values()}):
        sites = [s for s, r in results.items() if r["group"] == group]
        ids = set().union(*(set(plan["actions"][s]["targets"]) for s in sites))
        summary[group] = dict(
            sites=len(sites),
            genes=len({s.split(":")[0] for s in sites}),
            pairs_per_direction=len(sites) * 15,
            compounds_in_shortlists=sorted(ids),
            scaffolds_in_shortlists=len({features(chemistry[k]["smiles"])[1] for k in ids}),
            overlapping_primary_test_sites=[
                s for s in sites if plan["coverage"][s]["primary_partition"] == "test"
            ],
            overlapping_development_sites=[
                s for s in sites if plan["coverage"][s]["primary_partition"] == "development"
            ],
            read_concordance=mean(results[s]["read_concordance"] for s in sites),
            pairs_tied_on_either_read=sum(results[s]["pairs_tied_on_either_read"] for s in sites),
        )
        for direction in ("one_to_two", "two_to_one"):
            summary[group][direction] = {
                k: mean(results[s][direction][k] for s in sites) for k in ("no_read", "two_probe", "gain")
            }
    return dict(actions_sha256=digest(ACTIONS.read_bytes()), **frozen, summary=summary, by_site=results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["plan", "predict", "freeze", "grade"])
    parser.add_argument("folder", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--column", type=int, choices=(1, 2))
    a = parser.parse_args()
    if a.stage == "plan":
        record, _ = build(a.folder / "mask.json")
    elif a.stage == "predict":
        if a.column is None:
            parser.error("--column is required for predict")
        record = predictions(a.folder, a.column)
    elif a.stage == "freeze":
        record = dict(
            prediction_files_sha256=[digest((a.folder / f"prediction-{i}.json").read_bytes()) for i in (1, 2)]
        )
    else:
        record = score(a.folder, load(INV / "apsel-prediction-freeze.json"))
    store(a.out, record)


if __name__ == "__main__":
    main()
