"""Release the registered purchase receipts and freeze predictions before grading."""

import argparse
import gzip
import json
import subprocess
import sys
from decimal import Decimal
from itertools import combinations
from pathlib import Path

import numpy as np

from .covariance import display_order
from .informer import activity, posterior_activity
from .locked_choices import make_case
from .purchase_pipeline import _no_file_access, canonical, cell, checksum, predict
from .storage import current, digest

ACTION_SHA256 = "71d5f4eeb9a713b1db42d25a44d53557d673c01cac2d168ea793224c26ba3c77"
INPUT_SHA256 = "e67efb1948133855e5260fd7fe61c2457ef87174a64a0f94e6fa852f67cc2be3"
ACTION_REVISION = "5df4d55975e93751c3bff8152f2ab8de4b163be7"
REGISTRATION_URL = "https://osf.io/mdbvp/overview"


def load_gzip(path):
    with gzip.open(path, "rb") as stream:
        return json.load(stream)


def dump_gzip(path, payload):
    with path.open("xb") as stream:
        stream.write(gzip.compress(canonical(payload), compresslevel=4, mtime=0))


def load_commitment(inputs, action):
    if digest(inputs) != INPUT_SHA256 or digest(action) != ACTION_SHA256:
        raise ValueError("Expected the registered inputs and the publicly committed actions")
    masked, locked = load_gzip(inputs), load_gzip(action)
    if checksum(masked) != locked["input_sha256"]:
        raise ValueError("Action commitment has different inputs")
    return masked, locked


def release(root, keys, permitted):
    """Only decode numeric fields for requested, committed coordinates."""
    if not keys <= permitted or any(p not in ("A", "B") for p, _, _ in keys):
        raise ValueError("Requested readings outside the authorized coordinates")
    values = {}
    for panel, stage in (("A", "mills"), ("B", "harvard")):
        lookup = {f"{s},{c}".encode("ascii"): (p, s, c) for p, s, c in keys if p == panel}
        if not lookup:
            continue
        path = root / "scoring" / stage / current(root, stage).name / "responses.csv"
        with path.open("rb") as stream:
            if stream.readline().rstrip() != b"source,variant_cell,mutant_native,mutant_strength":
                raise ValueError("Unexpected response vault schema")
            for line in stream:
                first = line.index(b",")
                end = line.index(b",", first + 1)
                key = lookup.get(line[:end])
                if key is None:
                    continue
                native, strength = line[end + 1 :].strip().split(b",")
                value = None
                if native and strength:
                    pc, v = Decimal(native.decode("ascii")), Decimal(strength.decode("ascii"))
                    if not pc.is_finite() or not v.is_finite() or v != 100 - pc:
                        raise ValueError(f"Inconsistent deposited strength at {key}")
                    value = str(v)
                elif native or strength:
                    raise ValueError(f"Incomplete encoding at {key}")
                if key in values and values[key] != value:
                    raise ValueError(f"Conflicting duplicate response at {key}")
                values[key] = value
    return {key: values.get(key) for key in keys}


def committed_coordinates(masked, locked):
    by_site = {s: {tuple(cell(r)) for r in spec["rows"]} for s, spec in masked["sites"].items()}
    allow = set()
    for name, plans in locked["policies"].items():
        if plans.keys() != by_site.keys():
            raise ValueError(f"Changed site roster for {name}")
        for site, plan in plans.items():
            keys = list(
                map(tuple, plan["cells"] if name.startswith("uniform/") else plan["purchases"])
            )
            if len(set(keys)) != len(keys) or not set(keys) <= by_site[site]:
                raise ValueError(f"Unrecognized committed coordinates for {name}, {site}")
            allow.update(keys)
    return allow


def receipt(keys, values):
    return [{"cell": key, "strength": values[tuple(key)]} for key in keys]


def receipt_info(reads):
    return dict(slots=len(reads), unavailable=sum(r["strength"] is None for r in reads))


def predict_site(site, plan, reads):
    return predict(
        {
            "policy": "test",
            "commitment_sha256": ACTION_SHA256,
            "sites": {
                site: {
                    "target_compounds": plan["target_compounds"],
                    "target_cells": plan["target_cells"],
                    "prior": plan["prior"],
                    "readings": [r["strength"] for r in reads],
                }
            },
        }
    )["sites"][site]


def fixed_predictions(job):
    result = {}
    for name, plans in job["plans"].items():
        records = {}
        for site, plan in plans.items():
            reads = job["receipts"][name][site]
            if name == "boise_style":
                profiles = np.asarray(job["binary"]["profiles"])
                compound_index = {cid: i for i, cid in enumerate(job["binary"]["compounds"])}
                mapping = {tuple(k): cid for k, cid in job["coordinates"][site]}
                queries = [compound_index[mapping[tuple(r["cell"])]] for r in reads]
                targets = [mapping[tuple(c)] for c in plan["target_cells"]]
                target_indices = [compound_index[c] for c in targets]
                values = [
                    activity(None if r["strength"] is None else Decimal(r["strength"]))
                    for r in reads
                ]
                means = posterior_activity(profiles, queries, target_indices, values)
                group = {}
                for i in display_order(means, targets):
                    group.setdefault(float(means[i]), []).append(targets[i])
                ranking = dict(
                    target_cells=plan["target_cells"],
                    means=means.tolist(),
                    rank_groups=list(group.values()),
                    pair_probabilities=None,
                )
            else:
                if name in ("zero_wt", "zero_fitted"):
                    prior = job["plans"]["main/optimized_b"][site]
                    n = len(plan["target_cells"])
                    plan = plan | {
                        "target_compounds": prior["target_compounds"],
                        "prior": dict(
                            means=plan["prior_means"],
                            queries=[],
                            latent=[r[:n] for r in prior["prior"]["latent"][:n]],
                            noise=prior["prior"]["noise"][:n],
                        ),
                    }
                ranking = predict_site(site, plan, reads)
            records[site] = ranking
        result[name] = records
    return result


def uniform_predictions(job):
    site, screen = job["site"], job["screen"]
    spec = job["spec"]
    # Build the one common prior, then give each counterfactual only its own two outcomes.
    model = make_case(spec, job["fit"], "full").model
    targets = spec["targets"]
    rows = spec["rows"]
    lookup = {tuple(cell(r)): i for i, r in enumerate(rows) if r["panel"] == screen}
    reads = job["receipts"]
    probes = [lookup[tuple(r["cell"])] for r in reads]
    target_ids = [rows[i]["compound"] for i in targets]
    target_cells = [cell(rows[i]) for i in targets]
    prediction_rows = []
    for a, b in combinations(range(len(probes)), 2):
        query = [probes[a], probes[b]]
        indices = list(dict.fromkeys([*targets, *query]))
        plan = dict(
            target_compounds=target_ids,
            target_cells=target_cells,
            prior=dict(
                means=model.mean[indices].tolist(),
                latent=model.latent[np.ix_(indices, indices)].tolist(),
                noise=model.noise[indices].tolist(),
                queries=[indices.index(i) for i in query],
            ),
        )
        pred = predict_site(site, plan, [reads[a], reads[b]])
        prediction_rows.append(
            [
                pred["means"],
                pred["rank_groups"],
                [p[2] for p in pred["pair_probabilities"]],
            ]
        )
    return dict(
        target_cells=target_cells,
        target_compounds=target_ids,
        site=site,
        screen=screen,
        order="all unordered pairs in receipt order",
        records=prediction_rows,
    )


def isolated(operation, data):
    proc = subprocess.run(
        [sys.executable, "-B", "-m", "kinase_study.test_reveal", operation],
        input=canonical(data),
        stdout=subprocess.PIPE,
        check=True,
    )
    return json.loads(proc.stdout)


def reveal(root, inputs, actions, out):
    masked, locked = load_commitment(inputs, actions)
    allowed = committed_coordinates(masked, locked)
    if out.exists():
        raise FileExistsError(out)
    pending = out.with_name(out.name + ".pending")
    pending.mkdir()
    values = release(root, allowed, allowed)
    uniform, fixed, receipts, stats = {}, {}, {}, {}
    for name, plans in locked["policies"].items():
        is_uniform = name.startswith("uniform/")
        (uniform if is_uniform else fixed)[name] = plans
        receipts[name] = {
            s: receipt(p["cells" if is_uniform else "purchases"], values) for s, p in plans.items()
        }
        by_site = {s: receipt_info(r) for s, r in receipts[name].items()}
        stats[name] = dict(
            receipt_sha256=checksum(receipts[name]),
            site_slots=by_site,
            total_slots=sum(r["slots"] for r in by_site.values()),
            total_unavailable=sum(r["unavailable"] for r in by_site.values()),
        )
        if is_uniform:
            stats[name]["realizations"] = sum(p["denominator"] for p in plans.values())
            stats[name]["slots_per_realization"] = 2
            stats[name]["unavailable_realization_slots"] = sum(
                by_site[s]["unavailable"] * (by_site[s]["slots"] - 1) for s in plans
            )
    dump_gzip(pending / "receipts.json.gz", receipts)

    predictions = isolated(
        "--fixed-worker",
        {
            "plans": fixed,
            "receipts": {k: receipts[k] for k in fixed},
            "coordinates": {
                s: [[cell(r), r["compound"]] for r in spec["rows"] if r["panel"] == "B"]
                for s, spec in masked["sites"].items()
            },
            "binary": dict(
                profiles=masked["binary_profiles"], compounds=masked["binary_compounds"]
            ),
        },
    )
    dump_gzip(pending / "fixed.json.gz", predictions)
    for name, records in predictions.items():
        stats[name]["prediction_sha256"] = checksum(records)

    for name, plans in uniform.items():
        screen = name.split("/")[1]
        hashes = {}
        for i, (s, plan) in enumerate(plans.items()):
            result = isolated(
                "--uniform-worker",
                {
                    "site": s,
                    "screen": screen,
                    "spec": masked["sites"][s],
                    "fit": masked["primary"],
                    "receipts": receipts[name][s],
                },
            )
            if len(result["records"]) != plan["denominator"]:
                raise ValueError("Wrong uniform realization count")
            filename = f"uniform-{screen}-{i:02}.json.gz"
            dump_gzip(pending / filename, result)
            hashes[s] = filename
        stats[name]["prediction_files_by_site"] = hashes

    primary = ("main/optimized_b", "main/gated_a_or_b")
    if predictions[primary[0]] != predictions[primary[1]]:
        raise ValueError("Identical primary receipts and priors generated different predictions")
    manifest = dict(
        registration=REGISTRATION_URL,
        action_revision=ACTION_REVISION,
        action_gzip_sha256=ACTION_SHA256,
        masked_inputs_gzip_sha256=INPUT_SHA256,
        unique_purchased_coordinates=len(values),
        unique_unavailable_coordinates=sum(v is None for v in values.values()),
        policies=stats,
        identical_primary_predictions=True,
        frozen_prediction_disagreement_ceiling=0.0,
        files={p.name: digest(p) for p in sorted(pending.iterdir())},
    )
    (pending / "freeze.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8", newline="\n"
    )
    pending.rename(out)
    return manifest


if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1] in ("--fixed-worker", "--uniform-worker"):
        sys.addaudithook(_no_file_access)
        fn = fixed_predictions if sys.argv[1] == "--fixed-worker" else uniform_predictions
        sys.stdout.buffer.write(canonical(fn(json.loads(sys.stdin.buffer.read()))))
    else:
        parser = argparse.ArgumentParser(description=__doc__)
        for key in ("root", "inputs", "actions", "out"):
            parser.add_argument(key, type=Path)
        args = parser.parse_args()
        result = reveal(args.root, args.inputs, args.actions, args.out)
        print(json.dumps({k: v for k, v in result.items() if k not in ("files", "policies")}))
