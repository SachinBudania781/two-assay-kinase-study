"""Extract the pinned Apsel Table S2 into a WT-only manifest and local read files."""

import argparse
import json
import re
from collections import Counter
from hashlib import sha256
from pathlib import Path

SOURCE = "910f7bb8404871ff0eb2fae86767e4e56c8a5588038b91dc17c9c780a02d6ebe"
URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC2880455.1/NIHMS69615-supplement-1.pdf"
ROW = re.compile(r"(PP\d+|S[12])\s+(\d+)\s+(.+?)\s+(-?\d+)\s+(-?\d+)\s+(-?\d+)")
VARIANT = re.compile(r"(.+) ([ACDEFGHIKLMNPQRSTVWY]\d+[ACDEFGHIKLMNPQRSTVWY])")
HEADERS = {
    "Supplementary Table 2",
    "Supplementary Table 2 continued",
    "Percent Inhibition",
    "Drug [ATP] (μM) Kinase Assay 1 Assay 2 Average",
}


def store(path, record):
    path.write_text(
        json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8", newline="\n"
    )


def identify(label):
    name = label.split(" (", 1)[0]
    variant = VARIANT.fullmatch(name)
    return variant.groups() if variant else (name, None)


def split_table(pages):
    manifest, reads = [], [{}, {}]
    seen = set()
    for page, lines in pages:
        ordinal = 0
        for line in map(str.strip, lines.splitlines()):
            if not line or line in HEADERS:
                continue
            match = ROW.fullmatch(line)
            if not match:
                raise ValueError(f"Unrecognized Table S2 line on page {page}")
            drug, atp, label, first, second, _ = match.groups()
            if (drug, label) in seen:
                raise ValueError(f"Duplicate reagent for {drug} and {label}")
            seen.add((drug, label))
            ordinal += 1
            cell = f"p{page}.r{ordinal}"
            construct, variant = identify(label)
            item = dict(
                compound=drug, atp_um=int(atp), label=label, construct=construct, variant=variant, row=cell
            )
            if variant:
                # Preserve native strings in separate reading files. No mutant value enters the mask.
                for destination, value in zip(reads, (first, second)):
                    destination[cell] = value
            else:
                item["wt_mean"] = (int(first) + int(second)) / 2
            manifest.append(item)
    return manifest, reads


def extract(pdf, folder):
    from pypdf import PdfReader

    if sha256(pdf.read_bytes()).hexdigest() != SOURCE:
        raise ValueError("Supply the archived PMC manuscript supplement specified in the README")
    document = PdfReader(pdf)
    manifest, reads = split_table((i + 1, document.pages[i].extract_text()) for i in range(30, 61))
    counts = Counter(r["compound"] for r in manifest)
    if counts != {**dict.fromkeys(("PP102", "PP121", "PP242", "PP487", "PP494"), 219), "S1": 193, "S2": 193}:
        raise ValueError("Incomplete native table")
    folder.mkdir(exist_ok=True, parents=True)
    store(folder / "mask.json", dict(source_sha256=SOURCE, rows=manifest))
    for k, values in enumerate(reads, 1):
        store(folder / f"read-{k}.json", dict(source_sha256=SOURCE, column=k, values=values))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    extract(args.pdf, args.folder)
