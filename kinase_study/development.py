"""Decode native response numbers only for eligible development cells."""

import math
from decimal import Decimal
from .model_data import observation_key
from .storage import current, read_rows


def approved_coordinates(root, observations):
    eligible = [r for r in observations if r["partition"] == "development"]
    allowed = {}
    test_positions = {(r["gene"], int(r["position"])) for r in observations if r["partition"] == "test"}
    for r in eligible:
        key = (r["panel"], r["source"], r["variant_cell"])
        if key in allowed or (r["gene"], int(r["position"])) in test_positions:
            raise ValueError("Development cell or residue overlaps the frozen roster")
        allowed[key] = r
    folder = current(root, "reagents")
    forbidden = {
        r["id"]
        for r in read_rows(folder / "reagents.csv")
        if r["position"] and (r["gene"], int(r["position"])) in test_positions
    }
    for r in read_rows(folder / "evidence.csv"):
        if r["id"] in forbidden and (r["panel"], r["source"], r["variant_cell"]) in allowed:
            raise ValueError("A test-residue reagent shares a development cell")
    return allowed


def read_approved(path, approved, *, exact=False):
    # The two leading CSV fields are unquoted source file/cell identifiers in these pinned vaults.
    # Inspect that key before decoding any response fields. Skip the entire payload for all other keys.
    lookup = {f"{source},{cell}".encode(): (source, cell) for source, cell in approved}
    if any(b'"' in k or k.count(b",") != 1 for k in lookup):
        raise ValueError("Unsupported vault key")
    result = {}
    with path.open("rb") as stream:
        if stream.readline().rstrip() != b"source,variant_cell,mutant_native,mutant_strength":
            raise ValueError("Unexpected scoring-store schema")
        for line in stream:
            comma = line.find(b",")
            end = line.find(b",", comma + 1)
            key = lookup.get(line[:end])
            if key is None:
                continue
            native, strength = line[end + 1 :].strip().split(b",")
            native = Decimal(native.decode("ascii"))
            value = Decimal(strength.decode("ascii"))
            if not math.isfinite(value) or not math.isclose(value, 100 - float(native), abs_tol=1e-10):
                raise ValueError("Invalid development response")
            if key in result and result[key] != (native, value):
                raise ValueError("Conflicting duplicate development cell")
            result[key] = native, value
    if result.keys() != approved:
        raise ValueError("Missing development response cells")
    return {key: value if exact else float(value) for key, (_, value) in result.items()}


def development_strengths(root, observations, subset=None, *, exact=False):
    allowed = approved_coordinates(root, observations)
    result = {}
    if subset is not None:
        allowed = {k: r for k, r in allowed.items() if (r["site"], r["panel"], r["compound"]) in subset}
        if len(allowed) != len(subset):
            raise ValueError("Requested a cell outside the development allowlist")
    for panel, name in (("A", "mills"), ("B", "harvard")):
        keys = {(s, c) for p, s, c in allowed if p == panel}
        path = root / "scoring" / name / current(root, name).name / "responses.csv"
        for (s, c), value in read_approved(path, keys, exact=exact).items():
            r = allowed[panel, s, c]
            result[observation_key(r)] = value
    return result


def development_labels(root, observations):
    strengths = development_strengths(root, observations)
    return {
        observation_key(r): (strengths[observation_key(r)] - r["wt"]) / r["scale"]
        for r in observations
        if r["partition"] == "development"
    }
