"""Map the original TPR-MET cellular-fitness data to frozen biochemical sites and ligands."""

import argparse
import csv
import gzip
import json
import re
from pathlib import Path

from rdkit import Chem

from .apsel_source import store
from .shortlists import features
from .storage import current, digest, number, read_rows

HOME = Path(__file__).resolve().parents[1]
FIXTURE = HOME / "fixtures/met-cell-inhibitors.json"
PIN = HOME / "inventory/met-fitness-crosswalk.json"
REVISION = "c2052b97e12859e71cebd4ccd947c02e1084bc51"
FILENAME = "WT_rosace_effect_all.tsv"
SHA = "e0bc22afeec2bfa56142ee9c2d1bb98b270ffb7b43d503c9c48f1cf3bd26e4c3"
OFFSET = 1058


def crosswalk(root, source):
    if digest(source) != SHA:
        raise ValueError("Use the pinned authors' TPR-MET score table")
    compounds = json.loads(FIXTURE.read_bytes())
    by_full = {}
    names = {}
    for token, c in compounds.items():
        if c["key"] is not None:
            if Chem.MolToInchiKey(Chem.MolFromSmiles(c["smiles"])) != c["key"]:
                raise ValueError("Compound structure disagrees with the pinned InChIKey")
            by_full[c["key"]] = token
        names[token] = {k: c[k] for k in c if k != "smiles"}
    with gzip.open(HOME / "inventory/structural-features.csv.gz", "rt", encoding="utf-8") as src:
        structural = {(r["site"], r["panel"], r["compound"]): r["direct"] for r in csv.DictReader(src)}
    menu = current(root, "shortlists") / "manifest.csv"
    sites = {}
    for r in read_rows(menu):
        if r["scope"] != "measured" or r["gene"] != "MET" or r["purchase"] != "eligible":
            continue
        record = sites.setdefault(r["site"], dict(partition=r["partition"], matches=[]))
        key = r["full"]
        if key in by_full:
            token = by_full[key]
            direct = structural[r["site"], r["panel"], r["compound"]]
            record["matches"].append(
                dict(
                    condition=token,
                    panel=r["panel"],
                    compound=r["compound"],
                    key=key,
                    direct=int(float(direct)) if direct else None,
                    shortlisted=r["shortlisted"] == "1",
                    dose_units="separate_endpoints",
                )
            )
    annotated = {}
    seen_conditions = set()
    with source.open(encoding="utf-8", newline="") as f:
        for line, r in enumerate(csv.DictReader(f, delimiter="\t"), 2):
            seen_conditions.add(r["inhibitor"])
            pos = int(r["position"])
            key = ("MET:" + r["wildtype"] + str(pos + OFFSET) + r["mutation"], r["inhibitor"])
            if r["type"] not in ("missense", "synonymous") or not re.fullmatch(
                r"p\.\([A-Z]\d+[A-Z=]\)", r["variants"]
            ):
                continue
            if (r["type"] == "synonymous") != (r["wildtype"] == r["mutation"]):
                raise ValueError("Fitness source WT and variant annotations disagree")
            if key in annotated:
                raise ValueError("Ambiguous released score for a substitution and condition")
            annotated[key] = line
    if seen_conditions != (set(compounds) | {"DMSO"}):
        raise ValueError("MET condition roster changed")
    for site, record in sites.items():
        variant = site.split(":")[1]
        synonymous = site[:-1] + variant[0]
        for match in record["matches"]:
            drug = match["condition"]
            match["score_rows"] = {
                tag: annotated.get((s, c))
                for tag, s, c in (
                    ("drug_mutant", site, drug),
                    ("drug_wt", synonymous, drug),
                    ("vehicle_mutant", site, "DMSO"),
                    ("vehicle_wt", synonymous, "DMSO"),
                )
            }
        record["matches"].sort(key=lambda v: (v["panel"], v["condition"]))
    return dict(
        repository="https://github.com/fraser-lab/MET_kinase_Inhibitor_DMS",
        revision=REVISION,
        source=FILENAME,
        sha256=SHA,
        construct="TPR-MET with exon 14 retained",
        phenotype="ROSACE_effects",
        vehicle="DMSO",
        site_offset=OFFSET,
        conditions=names,
        primary_manifest_sha256=digest(menu),
        sites=sites,
    )


def grade(source, plan):
    entries = [r["score_rows"] for s in plan["sites"].values() for r in s["matches"]]
    allowed = {index for rows in entries for index in rows.values() if index is not None}
    values = {}
    with source.open(encoding="utf-8", newline="") as f:
        for line, row in enumerate(csv.DictReader(f, delimiter="\t"), 2):
            if line in allowed:
                values[line] = number(row["ROSACE_effects"])
    results, qualified, matched = {}, [], []
    for site, record in plan["sites"].items():
        results[site] = []
        for a in record["matches"]:
            v = {k: values.get(idx) for k, idx in a["score_rows"].items()}

            def difference(condition):
                x, y = v[condition + "_mutant"], v[condition + "_wt"]
                return None if x is None or y is None else x - y

            drug, vehicle = difference("drug"), difference("vehicle")
            normalized = None if drug is None or vehicle is None else drug - vehicle
            results[site].append(
                dict(
                    condition=a["condition"],
                    panel=a["panel"],
                    compound=a["compound"],
                    drug_vs_wt=drug,
                    vehicle_vs_wt=vehicle,
                    inhibitor_specific=normalized,
                )
            )
            matched.append((site, a))
            if normalized is not None:
                qualified.append((site, a))
    registered_b = [(site, r) for site, r in qualified if r["panel"] == "B" and r["shortlisted"]]
    # The registered categories need a source probe and a matched pair of B targets.
    # With fewer than two matched targets at every site a category cannot be assigned.
    if any(sum(s == site for s, _ in registered_b) >= 2 for site in plan["sites"]):
        raise ValueError("Categorize the eligible registered target pairs before testing the contrast")
    compounds = json.loads(FIXTURE.read_bytes())
    used = {r["condition"] for _, r in qualified}
    return dict(
        crosswalk_sha256=digest(PIN),
        shared_minus_discordant=None,
        estimable=False,
        matched_primary_site_conditions=len(matched),
        informative_site_conditions=len(qualified),
        genes=1,
        informative_sites=sorted({s for s, _ in qualified}),
        informative_conditions=sorted(used),
        informative_scaffolds=len({features(compounds[k]["smiles"])[1] for k in used}),
        matched_shortlisted_B_targets=len(registered_b),
        shared_pairs=0,
        discordant_pairs=0,
        matches_with_missing_contact=sum(r["direct"] is None for _, r in matched),
        by_site=results,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("plan", "grade"))
    parser.add_argument("root", type=Path)
    parser.add_argument("source", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    plan = crosswalk(args.root, args.source)
    if args.stage == "plan":
        result = plan
    else:
        if plan != json.loads(PIN.read_bytes()):
            raise ValueError("MET crosswalk differs from the published roster")
        result = grade(args.source, plan)
    store(args.out, result)


if __name__ == "__main__":
    main()
