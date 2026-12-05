"""Local provenance, atomic stage publication and masked pair construction."""
import csv
import hashlib
import json
import math
import re
import uuid
from collections import Counter, defaultdict
from contextlib import contextmanager
from datetime import datetime, timezone
from decimal import Decimal
from pathlib import Path

LOCK = json.loads(Path(__file__).with_name("sources.lock.json").read_text())
SUB = r"[ACDEFGHIKLMNPQRSTVWY][1-9][0-9]*[ACDEFGHIKLMNPQRSTVWY]"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def source(root, name):
    path = root / "raw" / name
    if digest(path) != LOCK[name]["sha256"]:
        raise ValueError(f"Source checksum mismatch: {name}")
    return path


def number(value):
    if value is None or isinstance(value, bool):
        return None
    try:
        v = float(value)
    except (ValueError, TypeError):
        return None
    return v if math.isfinite(v) else None


def save_json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def strength(percent_control):
    return Decimal(100) - Decimal(str(percent_control))


@contextmanager
def table(path, fields):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields.split())
        writer.writeheader()
        yield writer


@contextmanager
def stage(root, name, *, purpose="masked ingestion or inventory"):
    generation = uuid.uuid4().hex
    parent = root / "masked" / name
    masked = parent / generation
    vault = root / "scoring" / name / generation
    for path in (masked, vault):
        path.mkdir(parents=True)
    with (root / "access.jsonl").open("a", encoding="utf-8") as log:
        log.write(json.dumps(dict(utc=datetime.now(timezone.utc).isoformat(), stage=name,
                                  purpose=purpose, generation=generation)) + "\n")
    counts = Counter()
    yield masked, vault, counts
    save_json(masked / "counts.json", counts)
    pointer = parent / (generation + ".tmp")
    pointer.write_text(generation, encoding="ascii")
    pointer.replace(parent / "CURRENT")


def current(root, name):
    parent = root / "masked" / name
    return parent / (parent / "CURRENT").read_text(encoding="ascii")


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as io:
        yield from csv.DictReader(io)


PAIR_FIELDS = "source batch compound gene state mutation variant wt wt_cell variant_cell wt_native wt_strength"


class PairWriter:
    """Group one native file at a time. Never return a mutant magnitude in a masked row."""
    def __init__(self, pairs, wt, vault, reject, counts):
        self.pairs, self.wt, self.vault, self.reject, self.counts = pairs, wt, vault, reject, counts

    def exclude(self, file, cell, reason):
        self.counts["excluded_" + reason] += 1
        self.reject.writerow(dict(source=file, cell=cell, reason=reason))

    def flush(self, file, records):
        groups = defaultdict(list)
        for r in records:
            groups[r["batch"], r["compound"], r["label"]].append(r)
        for (batch, compound, label), items in groups.items():
            if len(items) != 1:
                for item in items:
                    self.exclude(file, item["cell"], "duplicate_native_match")
                continue
            r = items[0]
            base = dict(source=file, batch=batch, compound=compound, gene=r["gene"], state=r["state"])
            if not r["mutation"]:
                self.wt.writerow(base | dict(wt=label, wt_cell=r["cell"], wt_native=r["value"],
                                             wt_strength=strength(r["value"])))
                self.counts["unique_wt"] += 1
                continue
            matches = groups.get((batch, compound, r["wt"]), [])
            if len(matches) != 1 or matches[0]["mutation"] or matches[0]["gene"] != r["gene"] or matches[0]["state"] != r["state"]:
                self.exclude(file, r["cell"], "missing_or_ambiguous_wt")
                continue
            ref = matches[0]
            self.pairs.writerow(base | dict(mutation=r["mutation"], variant=label, wt=r["wt"],
                wt_cell=ref["cell"], variant_cell=r["cell"], wt_native=ref["value"], wt_strength=strength(ref["value"])))
            self.vault.writerow(dict(source=file, variant_cell=r["cell"], mutant_native=r["value"],
                                     mutant_strength=strength(r["value"])))
            self.counts["matched_pairs"] += 1


@contextmanager
def pair_tables(masked, vault, counts):
    from contextlib import ExitStack
    with ExitStack() as stack:
        def writer(folder, filename, fields):
            return stack.enter_context(table(folder / filename, fields))
        yield PairWriter(writer(masked,"pairs.csv",PAIR_FIELDS),
                         writer(masked,"wt.csv","source batch compound gene state wt wt_cell wt_native wt_strength"),
                         writer(vault,"responses.csv","source variant_cell mutant_native mutant_strength"),
                         writer(masked,"exclusions.csv","source cell reason"),counts)


def sheet_dicts(sheet, header_row):
    rows = iter(sheet.iter_rows(min_row=header_row, values_only=True))
    headers = [str(x).strip() if x is not None else "" for x in next(rows)]
    for n, values in enumerate(rows, header_row + 1):
        if any(x is not None for x in values):
            yield n, dict(zip(headers, values))
