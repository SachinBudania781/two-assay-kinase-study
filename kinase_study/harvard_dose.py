"""Rebuild the Harvard WT shortlist and compare native rankings at 1 and 10 µM."""

import argparse
from collections import Counter, defaultdict
from decimal import Decimal
from itertools import combinations
from pathlib import Path
from statistics import mean

import numpy as np

from .apsel_source import store
from .chemistry import block_index, overlaps, rank_key
from .development import read_approved
from .harvard import run
from .locked_analysis import direction
from .shortlists import features
from .storage import LOCK, current, digest, read_rows


def identities(root):
    records = list(read_rows(current(root, "chemistry") / "identities.csv"))
    for row in records:
        for key in ("possible_keys", "possible_parents"):
            row[key] = set(filter(None, row[key].split("|")))
    return {
        (r["compound"], r["salt"]): r for r in records if r["panel"] == "B" and r["status"] == "valid"
    }, block_index(r for r in records if r["panel"] == "A" and r["measured"] == "1")


def distinct(rows):
    counts = Counter(r["compound"] for r in rows)
    base, shortlist = {}, {}
    for r in sorted(rows, key=rank_key):
        if counts[r["compound"]] == 1:
            base.setdefault(r["parent"], r)
            if r["target_eligible"]:
                shortlist.setdefault(r["parent"], r)
    return base, shortlist


def roster(root):
    ids, block = identities(root)
    prior = defaultdict(list)
    labels = set()
    reagents = {r["id"]: r for r in read_rows(current(root, "reagents") / "reagents.csv")}
    for r in read_rows(current(root, "shortlists") / "manifest.csv"):
        if r["scope"] == "measured" and r["panel"] == "B" and r["purchase"] == "eligible":
            label = reagents[r["reagent"]]
            labels.add((label["variant"], label["wt"], label["state"]))
            prior[r["site"]].append((r, label))
    candidate = defaultdict(list)
    folder = current(root, "harvard_10um")
    for r in read_rows(folder / "pairs.csv"):
        label = r["variant"], r["wt"], r["state"]
        ident = ids.get((r["compound"], r["batch"].split("-")[1]))
        if label in labels and ident:
            row = r | {k: ident[k] for k in ("full", "parent", "parent_smiles")}
            candidate[label].append(row | dict(target_eligible=not overlaps(block, row)))
    sites = {}
    used = set()
    for site, pairs in sorted(prior.items()):
        previous = [r for r, _ in pairs]
        label = pairs[0][1]
        new_menu, new_targets = distinct(candidate[label["variant"], label["wt"], label["state"]])
        old_targets = {r["parent"]: r for r in previous if r["target_status"] == "eligible"}
        old_short = [r["parent"] for r in sorted(previous, key=rank_key) if r["shortlisted"] == "1"]
        new_short = list(new_targets)[:6] if len(new_targets) >= 6 else []
        common = {
            r["parent"]: (r, new_targets[r["parent"]])
            for r in old_targets.values()
            if r["parent"] in new_targets
            and all(r[k] == new_targets[r["parent"]][k] for k in ("source", "batch", "full"))
        }
        matched = sorted(common, key=lambda key: rank_key(common[key][0]))

        def stats(rows):
            if not rows:
                return None
            values = [100 - float(r["wt_native"]) for r in rows]
            return dict(
                min=min(values),
                max=max(values),
                span=max(values) - min(values),
                scale=max(10.0, float(np.subtract(*np.percentile(values, [75, 25])))),
                at_or_above_100=sum(v >= 100 for v in values),
            )

        for r in previous + list(new_menu.values()) + list(new_targets.values()):
            used.add(r["source"])
        sites[site] = dict(
            partition=previous[0]["partition"],
            one_menu=len(previous),
            ten_menu=len(new_menu),
            one_target_menu=len(old_targets),
            ten_target_menu=len(new_targets),
            one_shortlist=old_short,
            ten_shortlist=new_short,
            one_wt=stats([old_targets[k] for k in old_short]),
            ten_wt=stats([new_targets[k] for k in new_short]),
            parent_overlap_unmatched_source_or_batch=sorted(
                set(old_targets) & set(new_targets) - set(common)
            ),
            one_missed_targets=sorted(set(old_targets) - set(common)),
            new_targets=sorted(set(new_targets) - set(old_targets)),
            matched={
                k: [
                    dict(
                        source=r["source"],
                        batch=r["batch"],
                        compound=r["compound"],
                        full=r["full"],
                        wt_cell=r["wt_cell"],
                        variant_cell=r["variant_cell"],
                        wt_native=r["wt_native"],
                    )
                    for r in common[k]
                ]
                for k in matched
            },
            matched_one_order=matched,
            matched_ten_order=sorted(common, key=lambda key: rank_key(common[key][1])),
            matched_scaffolds=sorted({features(common[k][1]["parent_smiles"])[1] for k in common}),
        )
    return dict(
        sites=sites,
        sources={s: LOCK[s] for s in sorted(used)},
        masked_inputs={
            name: digest(current(root, stage) / name)
            for name, stage in (("manifest.csv", "shortlists"), ("pairs.csv", "harvard_10um"))
        },
    )


def concordance(a, b):
    credits = []
    for i, j in combinations(range(len(a)), 2):
        x, y = direction(a[i], a[j]), direction(b[i], b[j])
        credits.append(0.5 + (x - 0.5) * (2 * y - 1))
    return dict(pairs=len(credits), credit=sum(credits), fraction=mean(credits) if credits else None)


def grade(root, plan):
    records = plan["sites"]
    readings = []
    for i, name in enumerate(("harvard", "harvard_10um")):
        allowed = {
            (m[i]["source"], m[i]["variant_cell"])
            for row in records.values()
            for m in row["matched"].values()
        }
        readings.append(
            read_approved(
                root / "scoring" / name / current(root, name).name / "responses.csv", allowed, exact=True
            )
        )
    by_site = {}
    for site, v in records.items():
        same = v["matched"]
        selected = v["matched_one_order"][:6]

        def compare(keys):
            wt, mutant, liability = [], [], []
            for i in (0, 1):
                cells = [same[k][i] for k in keys]
                wt.append([100 - Decimal(r["wt_native"]) for r in cells])
                mutant.append([readings[i][r["source"], r["variant_cell"]] for r in cells])
                liability.append([y - x for x, y in zip(wt[i], mutant[i])])
            return dict(
                wt=concordance(*wt),
                mutant=concordance(*mutant),
                mutant_minus_wt=concordance(*liability),
                mean_mutant_strength_shift=float(mean(b - a for a, b in zip(*mutant))) if keys else None,
            )

        by_site[site] = dict(
            all_common=compare(list(same)), common_six=compare(selected) if len(selected) == 6 else None
        )
    summary = {}
    for partition in ("development", "test"):
        sites = [site for site in records if records[site]["partition"] == partition]
        rows = [records[s] for s in sites]
        comps = [by_site[s] for s in sites]
        groups = dict(
            sites=len(sites),
            with_10um_menu=sum(bool(v["ten_menu"]) for v in rows),
            with_10um_shortlist=sum(bool(v["ten_shortlist"]) for v in rows),
            unchanged_shortlist=sum(set(v["one_shortlist"]) == set(v["ten_shortlist"]) for v in rows),
            sites_with_six_matched=sum(len(v["matched"]) >= 6 for v in rows),
            matched_site_compound_rows=sum(len(v["matched"]) for v in rows),
            unique_matched_compounds=len(set().union(*(set(v["matched"]) for v in rows))),
            unique_matched_scaffolds=len(set().union(*(set(v["matched_scaffolds"]) for v in rows))),
            old_shortlist_entries_lost_to_matching=sum(
                len(set(v["one_shortlist"]) - set(v["matched"])) for v in rows
            ),
        )
        for key in ("all_common", "common_six"):
            vals = [x[key] for x in comps if x[key] and x[key]["mutant"]["pairs"]]
            if vals:
                groups[key] = {
                    score: dict(
                        pairs=sum(v[score]["pairs"] for v in vals),
                        mean_site_agreement=mean(v[score]["fraction"] for v in vals),
                    )
                    for score in ("wt", "mutant", "mutant_minus_wt")
                }
        summary[partition] = groups
    return dict(summary=summary, by_site=by_site)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("ingest", "plan", "grade"))
    parser.add_argument("root", type=Path)
    parser.add_argument("file", type=Path, nargs="?")
    args = parser.parse_args()
    if args.stage == "ingest":
        print(run(args.root, dose_um=10))
        return
    if args.file is None:
        parser.error("output file is required")
    plan = roster(args.root)
    if args.stage == "plan":
        store(args.file, plan)
    else:
        import json

        pinned = Path(__file__).resolve().parents[1] / "inventory/harvard-dose-actions.json"
        if plan != json.loads(pinned.read_bytes()):
            raise ValueError("Dose-shift roster differs from the published plan")
        store(args.file, dict(plan_sha256=digest(pinned), **grade(args.root, plan)))


if __name__ == "__main__":
    main()
