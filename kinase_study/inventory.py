"""Verify native row accounting and compare wild-type binding strengths with KInhibition."""
import csv
import json
import platform
import re
from collections import Counter, defaultdict
from decimal import Decimal, InvalidOperation
from importlib.metadata import version
from pathlib import Path

from openpyxl.utils import get_column_letter

from .storage import LOCK, current, digest, read_rows, save_json, source, stage, strength, table

# First six names are the DiscoveRx and HGNC columns of Mills S2. The final
# bridge is NCBI Gene 51776, which lists both MLTK and ZAK under MAP3K20.
WT_ALIASES = {
    "ADCK3": "COQ8A", "ADCK4": "COQ8B", "CDC2L2": "CDK11A",
    "MST4": "STK26", "PAK7": "PAK5", "SgK110": "SBK3", "MLTK": "MAP3K20",
}

def wt_column(row, headers):
    label, gene = row["wt"], row["gene"]
    if label in headers:
        return label
    if row["state"] == "phosphorylated" and label == gene + "-phosphorylated":
        name = gene + "(p)"
    elif match := re.fullmatch(r"CDK4-cyclinD([13])", label):
        name = "CDK4+CCND" + match[1]
    elif match := re.fullmatch(r"\w+\(Kin\.Dom\.([12])-(?:N|C)-terminal\)", label):
        name = gene + "(dom" + match[1] + ")"
    elif "(" not in label and row["state"] == "unspecified":
        name = gene if gene in headers else WT_ALIASES.get(label)
    else:
        return None
    return name if name in headers else None


def reconcile(companion, wt_rows, output):
    with companion.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream)
        headers = next(rows)
        if headers[:3] != ["Compound", "HMS LINCS ID", "Dose"] or len(set(headers)) != len(headers):
            raise ValueError("Unexpected companion file header")
        columns = {label: i for i, label in enumerate(headers[3:], 3)}
        by_compound = defaultdict(list)
        source_rows = 0
        for i, row in enumerate(rows, 2):
            if len(row) != len(headers):
                raise ValueError(f"Bad companion row width at {i}")
            source_rows += 1
            if row[2].strip() == "1uM":
                by_compound["HMSL" + row[1].strip()].append((i, row))

    keys = [(r["compound"], wt_column(r, columns)) for r in wt_rows]
    multiplicity = Counter(keys)
    tally = Counter()
    max_diff = total_diff = Decimal(0)
    for r, (compound, label) in zip(wt_rows, keys):
        candidates = by_compound.get(compound, [])
        cell = observed = difference = ""
        if not candidates:
            status = "no_companion_dose"
        elif len(candidates) != 1:
            status = "ambiguous_companion_rows"
        elif label is None:
            status = "unresolved_reagent"
        elif multiplicity[compound, label] != 1:
            status = "ambiguous_native_match"
        else:
            i, values = candidates[0]
            j = columns[label]
            cell = f"{get_column_letter(j+1)}{i}"
            token = values[j].strip()
            try:
                observed = Decimal(token)
            except InvalidOperation:
                observed = None
            if observed is None or not observed.is_finite():
                status = "companion_missing_or_qualified"
                observed = token
            else:
                difference = Decimal(r["wt_strength"]) - observed
                magnitude = abs(difference)
                status = "different" if magnitude else "exact"
                total_diff += magnitude
                max_diff = max(max_diff, magnitude)
        tally[status] += 1
        output.writerow(dict(source=r["source"], wt_cell=r["wt_cell"], batch=r["batch"],
                             compound=compound, wt=r["wt"], companion_label=label,
                             companion_cell=cell, native_strength=r["wt_strength"],
                             companion_inhibition=observed, native_minus_companion=difference, status=status))

    compared = tally["exact"] + tally["different"]
    if not compared or sum(tally.values()) != len(wt_rows):
        raise ValueError("Incomplete companion comparison")
    return dict(native_wt_rows=len(wt_rows), companion_rows=source_rows,
                companion_one_micromolar_rows=sum(map(len, by_compound.values())),
                compared=compared, statuses=dict(tally), sum_abs_difference=str(total_diff),
                max_abs_difference=str(max_diff), mean_abs_difference=str(total_diff / compared))


def require_equal(observed, expected, label):
    if observed != expected:
        raise ValueError(f"{label}: expected {expected}, found {observed}")


def binding_counts(folder, counts, source_rows):
    unique_wt = {}
    audit = Counter()
    for r in read_rows(folder / "wt.csv"):
        key = r["source"], r["wt_cell"]
        if key in unique_wt:
            raise ValueError(f"Duplicate WT source cell {key}")
        unique_wt[key] = (r["batch"], r["compound"], r["wt"], r["wt_strength"])
        native = Decimal(r["wt_native"])
        require_equal(Decimal(r["wt_strength"]), strength(native), "WT conversion")
        audit["wt_native_zeros"] += native == 0
        audit["wt_native_outside_0_to_100"] += not 0 <= native <= 100
    variants = set()
    for r in read_rows(folder / "pairs.csv"):
        k = r["source"], r["variant_cell"]
        if k in variants or k in unique_wt:
            raise ValueError(f"Duplicate measurement cell {k}")
        variants.add(k)
        ref = unique_wt[r["source"], r["wt_cell"]]
        require_equal((r["batch"], r["compound"], r["wt"], r["wt_strength"]), ref, "WT partner")
    rejected = Counter("excluded_" + r["reason"] for r in read_rows(folder / "exclusions.csv"))
    require_equal(dict(rejected), {k: v for k, v in counts.items() if k.startswith("excluded_")}, "Exclusions")
    require_equal(len(unique_wt), counts["unique_wt"], "WT count")
    require_equal(len(variants), counts["matched_pairs"], "Matched variants")
    require_equal(len(unique_wt) + len(variants) + sum(rejected.values()), source_rows, "Native rows")
    return dict(audit)


def run(root):
    for name, pin in LOCK.items():
        require_equal(source(root, name).stat().st_size, pin["bytes"], name)
    folders = {name: current(root, name) for name in ("mills", "harvard", "kirhub")}
    stats = {name: json.loads((folder / "counts.json").read_text()) for name, folder in folders.items()}
    with stage(root, "inventory") as (masked, _, counts):
        for name, denominator in (("mills", "s3_rows"), ("harvard", "percent_control_rows")):
            stats[name].update(binding_counts(folders[name], stats[name], stats[name][denominator]))
        harvard = stats["harvard"]
        file_rows = list(read_rows(folders["harvard"] / "files.csv"))
        require_equal(sum(int(r["rows"]) for r in file_rows), harvard["data_rows"], "Harvard file totals")
        require_equal(harvard["other_endpoint_rows"] + harvard["percent_control_rows"], harvard["data_rows"],
                      "Harvard endpoint totals")
        ref = stats["kirhub"]
        require_equal(ref["eligible_variants"] + sum(v for k, v in ref.items() if k.startswith("excluded_")),
                      ref["s11_reagents"], "KIRHub row accounting")
        local_variants = list(read_rows(folders["kirhub"] / "variants.csv"))
        evidence = defaultdict(set)
        for row in read_rows(folders["kirhub"] / "evidence.csv"):
            evidence[row["gene"], row["mutation"]].add(row["drug"])
        for row in local_variants:
            substitution = row["ref"] + row["position"] + row["alt"]
            exact = len(evidence[row["gene"], substitution])
            require_equal(exact, int(row["exact_compounds"]), "Joint KIRHub compound count")
            if exact < 5:
                raise ValueError("KIRHub variant has fewer than five jointly measured compounds")
        positions = {(r["gene"], r["ref"], r["position"]) for r in local_variants}
        require_equal(positions, {(r["gene"], r["ref"], r["position"])
                                  for r in read_rows(folders["kirhub"] / "reference.csv")}, "KIRHub positions")
        require_equal(len(positions), ref["reference_positions"], "KIRHub position count")
        require_equal(len(local_variants), ref["eligible_variants"], "KIRHub variant count")
        with table(masked / "companion_wt.csv",
                   "source wt_cell batch compound wt companion_label companion_cell native_strength "
                   "companion_inhibition native_minus_companion status") as out:
            comparison = reconcile(root / "raw" / "companion.csv",
                                   list(read_rows(folders["harvard"] / "wt.csv")), out)
        package = Path(__file__).parent
        counts.update(verified_files=len(LOCK), verified_bytes=sum(p["bytes"] for p in LOCK.values()))
        report = dict(inputs=dict(counts), sources=stats, harvard_wt_comparison=comparison,
                      python=platform.python_version(),
                      libraries={p: version(p) for p in ("openpyxl", "xlrd", "et-xmlfile")},
                      parser_sha256={p.name: digest(p) for p in sorted(package.glob("*.py"))},
                      source_lock_sha256=digest(package / "sources.lock.json"))
        save_json(masked / "summary.json", report)
    return report
