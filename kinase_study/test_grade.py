"""Grade frozen test predictions against the vault and independently against native workbooks."""

import argparse
import json
import re
import subprocess
import sys
from collections import defaultdict
from decimal import Decimal
from itertools import combinations
from pathlib import Path

import xlrd

from .locked_analysis import paired_site
from .purchase_pipeline import _no_file_access, canonical, checksum
from .storage import digest, source
from .test_reveal import ACTION_SHA256, dump_gzip, load_commitment, load_gzip, release

SCORED_PREFIXES = ("main/", "hidden/", "batch/", "quartile/", "diverse/")
SCORED_CONTROLS = {"zero_wt", "zero_fitted", "two_b_leaders", "boise_style"}


def native_responses(root, keys):
    """Read the exact BIFF target coordinates with an independent rank-oriented parser."""
    by_source = defaultdict(list)
    for key in keys:
        panel, filename, _ = key
        if panel != "B" or not filename.startswith("kinomescan/"):
            raise ValueError("Grade only the native Harvard targets")
        by_source[filename].append(key)
    result = {}
    for filename, refs in sorted(by_source.items()):
        book = xlrd.open_workbook(source(root, filename), on_demand=True)
        try:
            sheet = book.sheet_by_name("Data")
            for key in refs:
                m = re.fullmatch(r"Data!([A-Z]+)([1-9][0-9]*)", key[2])
                if m is None:
                    raise ValueError(f"Unexpected native address {key}")
                col = 0
                for char in m[1]:
                    col = 26 * col + ord(char) - ord("A") + 1
                if sheet.cell_value(0, col - 1) != "% Control":
                    raise ValueError(f"Incorrect native response column {key}")
                native = sheet.cell(int(m[2]) - 1, col - 1)
                if native.ctype == xlrd.XL_CELL_NUMBER:
                    value = Decimal(100) - Decimal(str(native.value))
                    result[key] = str(value)
                elif native.ctype in (xlrd.XL_CELL_EMPTY, xlrd.XL_CELL_BLANK):
                    result[key] = None
                else:
                    raise ValueError(f"Unexpected native cell type at {key}")
        finally:
            book.release_resources()
    return result


def as_decimal(value):
    return None if value is None else Decimal(value)


def verify_freeze(folder, published):
    if (folder / "freeze.json").read_bytes() != published.read_bytes():
        raise ValueError("Prediction manifest differs from the published freeze")
    manifest = json.loads(published.read_bytes())
    if manifest["action_gzip_sha256"] != ACTION_SHA256:
        raise ValueError("Prediction freeze has different actions")
    for name, expected in manifest["files"].items():
        if digest(folder / name) != expected:
            raise ValueError(f"Prediction artifact changed after freeze: {name}")
    return manifest


def ranking_credit(ids, groups, truth, band=0):
    """Rank-group comparison to ascending native strength grades known pairs independently."""
    order = {cid: rank for rank, group in enumerate(groups) for cid in group}
    if sorted(cid for group in groups for cid in group) != sorted(ids):
        raise ValueError("Frozen rank groups do not match target IDs")
    twice = missing = 0
    for (a, y), (b, z) in combinations(zip(ids, truth), 2):
        if y is None or z is None:
            missing += 1
        elif abs(y - z) <= band or order[a] == order[b]:
            twice += 1
        elif (y > z) == (order[a] < order[b]):
            twice += 2
    return twice / 2, missing


def reconcile(means, groups, ids, truth, native, *, band=0):
    score = paired_site(means, means, truth, tie_band=band)
    credit, missing = ranking_credit(ids, groups, native, band)
    known = score["direct"]
    if score["missing_pairs"]:
        known = 0
        observed = [(m, y) for m, y in zip(means, truth) if y is not None]
        for (m, y), (n, z) in combinations(observed, 2):
            known += 0.5 if m == n or abs(y - z) <= band else int((m > n) == (y > z))
    if missing != score["missing_pairs"] or known != credit:
        raise ValueError("Native and vault rank scores disagree")
    return score["direct"], credit, missing


def grade_job(job):
    results = {}
    for policy, sites in job["fixed"].items():
        report = {}
        for s, record in sites.items():
            truth = list(map(as_decimal, record["truth"]))
            native = list(map(as_decimal, record["native"]))
            pred = record["prediction"]
            exact, known, missing = reconcile(
                pred["means"], pred["rank_groups"], record["ids"], truth, native
            )
            tie, tie_known, _ = reconcile(
                pred["means"], pred["rank_groups"], record["ids"], truth, native, band=1
            )
            report[s] = dict(
                credit=exact,
                known_credit=known,
                missing_pairs=missing,
                tie_band_credit=tie,
                tie_band_known_credit=tie_known,
            )
        results[policy] = report
    return results


def grade_uniform(job):
    truth = list(map(as_decimal, job["truth"]))
    native = list(map(as_decimal, job["native"]))
    ids = job["prediction"]["target_compounds"]
    records = job["prediction"]["records"]
    n = len(records)
    total = known_total = tie_total = tie_known_total = missing_total = 0
    for means, groups, _ in records:
        exact, known, missing = reconcile(means, groups, ids, truth, native)
        tie, tie_known, _ = reconcile(means, groups, ids, truth, native, band=1)
        total += exact or 0
        known_total += known
        tie_total += tie or 0
        tie_known_total += tie_known
        missing_total += missing
    return dict(
        realizations=n,
        credit=None if missing_total else total / n,
        known_credit=known_total / n,
        tie_band_credit=None if missing_total else tie_total / n,
        tie_band_known_credit=tie_known_total / n,
        missing_pairs=missing_total // n,
    )


def run_worker(operation, data):
    proc = subprocess.run(
        [sys.executable, "-B", "-m", "kinase_study.test_grade", operation],
        input=canonical(data),
        stdout=subprocess.PIPE,
        check=True,
    )
    return json.loads(proc.stdout)


def grade(root, inputs, actions, freeze, published, output, *, policies=None):
    masked, locked = load_commitment(inputs, actions)
    manifest = verify_freeze(freeze, published)
    fixed = load_gzip(freeze / "fixed.json.gz")
    plans = locked["policies"]
    if policies is None:
        fixed_names = {p for p in plans if p.startswith(SCORED_PREFIXES) or p in SCORED_CONTROLS}
        uniform_names = ("uniform/A", "uniform/B")
    else:
        fixed_names = set(policies)
        if not fixed_names or not fixed_names <= fixed.keys():
            raise ValueError("Requested grading policies are outside the frozen fixed predictions")
        uniform_names = ()
    ids = {
        tuple((r["panel"], r["source"], r["variant_cell"])): r["compound"]
        for spec in masked["sites"].values()
        for r in spec["rows"]
    }
    allowed = {
        tuple(k) for p in fixed_names for row in plans[p].values() for k in row["target_cells"]
    }
    truth = release(root, allowed, allowed)
    native = native_responses(root, allowed)
    for key in allowed:
        if as_decimal(truth[key]) != as_decimal(native[key]):
            raise ValueError(f"Native and vault readings disagree at {key}")

    def item(pred, registered):
        if pred["target_cells"] != registered:
            raise ValueError("Grading coordinates differ from the commitment")
        keys = list(map(tuple, registered))
        return dict(
            truth=[truth[c] for c in keys],
            native=[native[c] for c in keys],
            ids=[ids[c] for c in keys],
            prediction=pred,
        )

    jobs = {}
    for p in sorted(fixed_names):
        if checksum(fixed[p]) != manifest["policies"][p]["prediction_sha256"]:
            raise ValueError(f"Changed predictions in {p}")
        jobs[p] = {s: item(pred, plans[p][s]["target_cells"]) for s, pred in fixed[p].items()}
    scores = run_worker("--fixed-worker", {"fixed": jobs})
    for p in uniform_names:
        scores[p] = {}
        files = manifest["policies"][p]["prediction_files_by_site"]
        for s, name in files.items():
            pred = load_gzip(freeze / name)
            if len(pred["records"]) != plans[p][s]["denominator"]:
                raise ValueError("Changed uniform enumeration")
            scores[p][s] = run_worker(
                "--uniform-worker", item(pred, plans["main/optimized_b"][s]["target_cells"])
            )
    result = dict(
        freeze_sha256=digest(published),
        scored_policies=len(scores),
        independently_reconciled_target_cells=len(allowed),
        scores=scores,
        truth_by_cell=[[list(k), truth[k]] for k in sorted(truth)],
    )
    dump_gzip(output, result)
    return result


if __name__ == "__main__":
    if len(sys.argv) == 2 and sys.argv[1] in ("--fixed-worker", "--uniform-worker"):
        sys.addaudithook(_no_file_access)
        fn = grade_job if sys.argv[1] == "--fixed-worker" else grade_uniform
        sys.stdout.buffer.write(canonical(fn(json.loads(sys.stdin.buffer.read()))))
    else:
        parser = argparse.ArgumentParser(description=__doc__)
        for key in ("root", "inputs", "actions", "freeze", "published", "output"):
            parser.add_argument(key, type=Path)
        args = parser.parse_args()
        result = grade(
            args.root, args.inputs, args.actions, args.freeze, args.published, args.output
        )
        print(
            f"Reconciled {result['independently_reconciled_target_cells']} native targets for "
            f"{result['scored_policies']} policy variants."
        )
