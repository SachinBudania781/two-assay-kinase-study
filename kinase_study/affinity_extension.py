"""Read native Davis/Karaman affinity matrices and compare identifiable WT–mutant orders."""

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations
from math import inf, log10
from pathlib import Path
import re

import xlrd

from .apsel_source import store
from .shortlists import features
from .storage import SUB, current, digest, read_rows

HOME = Path(__file__).resolve().parents[1]
SOURCES = {
    "davis-reagents.xls": (
        "10.1038%2Fnbt.1990/MediaObjects/41587_2011_BFnbt1990_MOESM3_ESM.xls",
        "69c2957c1fa1b5ba032721031af2fffe1eb896acd0723829e4500da8f75779c9",
    ),
    "davis-affinities.xls": (
        "10.1038%2Fnbt.1990/MediaObjects/41587_2011_BFnbt1990_MOESM5_ESM.xls",
        "e47821b2e959ff22aa6d1613b236a63fb530f0da19cfa8d45408598cf27498d7",
    ),
    "karaman.pdf": (
        "10.1038%2Fnbt1358/MediaObjects/41587_2008_BFnbt1358_MOESM2_ESM.pdf",
        "a6f57862f1cbb05183e899343c8a64f266f9e8a3426dce99869c33289064414e",
    ),
}
KARAMAN_COLUMNS = (
    "ABT-869 AMG-706 AST-487 AZD-1152HQPA BIRB-796 BMS-387032/SNS-032 CHIR-258/TKI-258 CHIR-265/RAF-265",
    "CI-1033 CP-690550 CP-724714 Dasatinib EKB-569 Erlotinib Flavopiridol Gefitinib",
    "GW-2580 GW-786034 Imatinib JNJ-7706621 Lapatinib LY-333531 MLN-518 MLN-8054",
    "PI-103 PKC-412 PTK-787 Roscovitine/CYC-202 SB-202190 SB-203580 SB-431542 Sorafenib",
    "Staurosporine SU-14813 Sunitinib VX-680/MK-0457 VX-745 ZD-6474",
)
# Source-native aliases confirmed by the compound tables or catalog synonyms.
ALIASES = {
    "gw786034": "pazopanib",
    "zd6474": "vandetanib",
    "gw572016": "lapatinib",
    "sti571": "imatinib",
    "iciressa": "gefitinib",
    "amn107": "nilotinib",
    "foretinib": "exel2880gsk1363089",
    "exel2880": "exel2880gsk1363089",
    "xl880": "exel2880gsk1363089",
    "gsk1363089": "exel2880gsk1363089",
    "pf02341066": "crizotinib",
    "midostaurin": "pkc412",
    "canertinib": "ci1033",
    "barasertibhqpa": "azd1152hqpa",
    "tofacitinib": "cp690550",
    "tandutinib": "mln518",
    "linifanib": "abt869",
    "motesanib": "amg706",
    "seliciclib": "roscovitinecyc202",
    "axitinib": "ag013736",
    "quizartinib": "ac220",
    "vatalanib": "ptk787",
    "dovitinib": "chir258tki258",
    "sns032": "bms387032sns032",
    "vx680": "vx680mk0457",
}


@dataclass(frozen=True)
class Interval:
    low: float
    high: float
    low_open: bool = False
    high_open: bool = False


def strength_interval(native):
    value = str(native).strip().replace(" ", "")
    if value == "":
        return None  # A screen-negative blank does not establish a measured Kd bound.
    if value in ("0", "0.0"):
        return None  # Printed zero has no finite log and no documented lower numerical bound.
    match = re.fullmatch(r"([<>]=?)?(\d+(?:\.\d+)?|\.\d+)(?:[Ee]([+-]?\d+))?", value)
    if not match:
        raise ValueError(f"Unexpected affinity qualifier: {native!r}")
    comparator, number, exponent = match.groups()
    strength = 9 - log10(float(number)) - int(exponent or 0)
    if comparator and comparator.startswith(">"):
        return Interval(-inf, strength, True, comparator == ">")
    if comparator and comparator.startswith("<"):
        return Interval(strength, inf, comparator == "<", True)
    return Interval(strength, strength)


def order(a, b):
    if a is None or b is None:
        return None
    if a.low > b.high or (a.low == b.high and (a.low_open or b.high_open)):
        return 1
    if b.low > a.high or (b.low == a.high and (b.low_open or a.high_open)):
        return -1
    return 0 if a.low == a.high == b.low == b.high else None


def native_davis(folder):
    data = xlrd.open_workbook(folder / "davis-affinities.xls").sheet_by_index(0)
    meta = xlrd.open_workbook(folder / "davis-reagents.xls").sheet_by_index(0)
    if (data.nrows, data.ncols, meta.nrows) != (443, 75, 443):
        raise ValueError("Unexpected Davis table dimensions")
    compounds = data.row_values(0)[3:]
    rows = {}
    for i in range(1, data.nrows):
        accession, gene, label, *vals = data.row_values(i)
        metadata = meta.row_values(i)
        if metadata[:3] != [accession, gene, label] or label in rows:
            raise ValueError("Davis affinity/reagent row mismatch")
        rows[label] = dict(
            accession=accession,
            gene=gene,
            mutant=metadata[3] == "YES",
            coord=f"{data.name}!row{i + 1}",
            cells=dict(zip(compounds, vals)),
        )
    return rows, compounds


def native_karaman(folder):
    import pdfplumber

    rows, blocks = {}, []
    with pdfplumber.open(folder / "karaman.pdf") as doc:
        for i in range(7, 22):
            chunk, segment = divmod(i - 7, 3)
            columns = KARAMAN_COLUMNS[chunk].split()
            words = doc.pages[i].extract_words(x_tolerance=1.1, y_tolerance=2)
            anchors = sorted(
                (
                    w
                    for w in words
                    if w["top"] > 59
                    and 30 < w["x0"] < 68
                    and re.fullmatch(r"[A-Z]{1,4}_?\d+\.\d+\^?", w["text"])
                ),
                key=lambda w: w["top"],
            )
            if chunk == 0:
                blocks.append([])
            if not anchors or (chunk and len(anchors) != len(blocks[segment])):
                raise ValueError(f"Karaman accession rows do not align on page {i + 1}")
            for j, anchor in enumerate(anchors):
                on_row = [w for w in words if abs(w["top"] - anchor["top"]) < 1.6]
                values = dict.fromkeys(columns, "")
                for token in on_row:
                    x = (token["x0"] + token["x1"]) / 2
                    if x < 235:
                        continue
                    k = round((x - 257.5) / 43.35)
                    if not 0 <= k < len(columns) or abs(x - (257.5 + 43.35 * k)) > 9:
                        raise ValueError(f"Unrecognized affinity column on page {i + 1}: {token}")
                    col = columns[k]
                    if values[col]:
                        raise ValueError(f"Multiple affinity cells for one coordinate on page {i + 1}")
                    values[col] = token["text"]
                if chunk == 0:
                    gene = " ".join(
                        w["text"] for w in sorted(on_row, key=lambda w: w["x0"]) if 81 <= w["x0"] < 140
                    )
                    label = " ".join(
                        w["text"] for w in sorted(on_row, key=lambda w: w["x0"]) if 140 <= w["x0"] < 230
                    )
                    if not label or label in rows or not gene:
                        raise ValueError(
                            f"Ambiguous Karaman reagent on page {i + 1} row {j + 1}: {gene} {label}"
                        )
                    blocks[segment].append(label)
                    rows[label] = dict(
                        accession=anchor["text"],
                        gene=gene,
                        mutant=bool(re.search(r"\(" + SUB + r"\)", label)),
                        coord=[],
                        cells={},
                    )
                label = blocks[segment][j]
                if rows[label]["accession"] != anchor["text"]:
                    raise ValueError(f"Karaman row order changed on page {i + 1} row {j + 1}")
                rows[label]["coord"].append(f"p{i + 1}.r{j + 1}")
                rows[label]["cells"].update(values)
    if len(rows) != 317:
        raise ValueError(f"Expected 317 Karaman reagents, got {len(rows)}")
    return rows, [c for group in KARAMAN_COLUMNS for c in group.split()]


def norm(text):
    key = re.sub(r"[^a-z0-9]", "", text.lower())
    return ALIASES.get(key, key)


def reagent_pairs(rows):
    for label, mutant in rows.items():
        match = re.search(r"\((" + SUB + r")\)", label)
        if not mutant["mutant"] or not match:
            continue
        wt_label = label[: match.start()] + label[match.end() :]
        wt = rows.get(wt_label)
        if wt and not wt["mutant"] and (wt["accession"], wt["gene"]) == (mutant["accession"], mutant["gene"]):
            variant = match[1]
            if mutant["gene"] == "BRAF" and variant == "V599E":
                variant = "V600E"
            site = mutant["gene"] + ":" + variant
            yield label, wt_label, site


def within(rows, compounds):
    counts = Counter()
    for mut, wt, _ in reagent_pairs(rows):
        a = {k: strength_interval(v) for k, v in rows[mut]["cells"].items()}
        b = {k: strength_interval(v) for k, v in rows[wt]["cells"].items()}
        counts["compound_pairs"] += len(compounds) * (len(compounds) - 1) // 2
        for x, y in combinations(compounds, 2):
            oo = order(a[x], a[y]), order(b[x], b[y])
            if None in oo:
                continue
            counts["jointly_identifiable_orders"] += 1
            if 0 in oo:
                counts["ties"] += 1
            elif oo[0] == oo[1]:
                counts["concordant"] += 1
            else:
                counts["reversed"] += 1
    return dict(counts)


def names_from_primary(root, compounds):
    possible = defaultdict(set)
    smiles_by_full = {}
    for r in read_rows(current(root, "chemistry") / "identities.csv"):
        if r["status"] == "valid" and r["full"]:
            smiles_by_full[r["full"]] = r["parent_smiles"]
            for name in r["name"].split(";"):
                possible[norm(name)].add((r["parent"], r["full"]))
    matches = {c: next(iter(possible[norm(c)])) for c in compounds if len(possible[norm(c)]) == 1}
    return matches, sorted({features(smiles_by_full[v[1]])[1] for v in matches.values()})


def lineage(d, k, dnames, knames, common):
    def annotations(row):
        return row["gene"], row["accession"].split(".")[0], row["mutant"]

    def subtype(rows, names):
        private = set(names) - set(common)
        candidates = []
        for mut, wt, site in reagent_pairs(rows):
            joint = sum(
                all(strength_interval(rows[r]["cells"][names[c]]) is not None for r in (mut, wt))
                for c in private
            )
            if joint >= 6:
                candidates.append(site)
        return sorted(set(candidates))

    stats = Counter()
    identical_profiles = []
    for label in sorted(d.keys() & k.keys()):
        left, right = d[label], k[label]
        if annotations(left) != annotations(right):
            continue
        stats["same_label_and_refseq_base_rows"] += 1
        stats["also_same_refseq_version"] += left["accession"] == right["accession"]
        stats["mutant_rows"] += left["mutant"]
        a = [strength_interval(left["cells"][dnames[v]]) for v in common]
        b = [strength_interval(right["cells"][knames[v]]) for v in common]
        exact = [
            (x.low, y.low)
            for x, y in zip(a, b)
            if x is not None and y is not None and x.low == x.high and y.low == y.high
        ]
        stats["joint_numeric_cells"] += len(exact)
        stats["identical_numeric_cells"] += sum(x == y for x, y in exact)
        if len(exact) >= 6 and all(x == y for x, y in exact):
            identical_profiles.append(label)
    return dict(
        same_label_numerical_audit=dict(stats),
        at_least_six_identical_full_numeric_profiles=identical_profiles,
        six_quantified_panel_only_candidates=dict(davis=subtype(d, dnames), karaman=subtype(k, knames)),
        benchmark_derivative="https://pmc.ncbi.nlm.nih.gov/articles/PMC6129291/",
        primary_campaigns="Harvard and Mills used percent control. Native tables here report equilibrium affinity.",
    )


def analyze(root, davis, karaman):
    primary = {
        r["site"]
        for r in read_rows(HOME / "inventory/site-coverage.csv")
        if r["scope"] == "measured" and r["status"] == "eligible"
    }
    result = {}
    primary_rows = [
        r
        for r in read_rows(current(root, "shortlists") / "manifest.csv")
        if r["scope"] == "measured" and r["purchase"] == "eligible"
    ]
    for name, (rows, compounds) in (("davis", davis), ("karaman", karaman)):
        pairs = list(reagent_pairs(rows))
        matches, scaffolds = names_from_primary(root, compounds)
        matching_keys = {full for _, full in matches.values()}
        matching_sites = {site for _, _, site in pairs}
        result[name] = dict(
            panel_reagents=len(rows),
            panel_compounds=len(compounds),
            site_count=len({s for _, _, s in pairs}),
            total_construct_pairs=len(pairs),
            primary_sites=sorted({s for _, _, s in pairs} & primary),
            matched_primary_catalog_compounds=matches,
            matched_catalog_scaffolds=scaffolds,
            matched_primary_measured_site_compounds={
                panel: len(
                    {
                        (r["site"], r["full"])
                        for r in primary_rows
                        if r["panel"] == panel and r["full"] in matching_keys and r["site"] in matching_sites
                    }
                )
                for panel in ("A", "B")
            },
            state_preserving_construct_pairs={
                m: dict(wt=w, site=s, mutant_coord=rows[m]["coord"], wt_coord=rows[w]["coord"])
                for m, w, s in pairs
            },
            affinity_cells=sum(bool(v) for row in rows.values() for v in row["cells"].values()),
            screened_blanks=sum(v == "" for row in rows.values() for v in row["cells"].values()),
            within_endpoint=within(rows, compounds),
        )
    d, dn = davis
    k, kn = karaman
    dnames, knames = {norm(x): x for x in dn}, {norm(x): x for x in kn}
    common = sorted(dnames.keys() & knames.keys())
    result["cross_panel"] = dict(
        overlapping_compounds={key: [dnames[key], knames[key]] for key in common},
        overlapping_exact_substitutions=sorted(
            {s for _, _, s in reagent_pairs(d)} & {s for _, _, s in reagent_pairs(k)}
        ),
        independent_runs_verified=None,
        confirmed_disjoint_transfer_sites=0,
        comparable_run_level_reuse=None,
        **lineage(d, k, dnames, knames, common),
    )
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("source_folder", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    for filename, (_, sha) in SOURCES.items():
        if digest(a.source_folder / filename) != sha:
            raise ValueError(f"Source checksum mismatch: {filename}")
    records = analyze(a.root, native_davis(a.source_folder), native_karaman(a.source_folder))
    store(
        a.out,
        dict(
            sources={
                f: dict(url="https://static-content.springer.com/esm/art%3A" + u, sha256=v)
                for f, (u, v) in SOURCES.items()
            },
            unit="nM",
            **records,
        ),
    )


if __name__ == "__main__":
    main()
