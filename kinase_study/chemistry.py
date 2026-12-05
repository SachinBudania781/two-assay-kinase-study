"""Standardize deposited structures and separate purchase eligibility from target overlap."""

from collections import Counter, defaultdict
from decimal import Decimal
import re

from openpyxl import load_workbook
from rdkit import Chem, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize

from .storage import LOCK, current, digest, number, read_rows, save_json, sheet_dicts, source, stage, table

IDENTITY = (
    "panel compound salt row name smiles supplied_key full parent parent_smiles drawing_key "
    "deposited_inchi_key possible_keys possible_parents status drawing_status measured"
)
MENU = (
    "site panel reagent compound salt batch source source_sha256 wt_cell variant_cell wt_native "
    "variant_present dose_nm state screen_id release stock_id full parent identity_row purchase "
    "measured_target catalog_target measured_matches catalog_matches"
)
KEY = re.compile(r"[A-Z]{14}-[A-Z]{10}-[A-Z]")


def identifiers(mol):
    if mol is None or not mol.GetNumAtoms():
        return "", "", ""
    parent = rdMolStandardize.FragmentParent(mol)
    return (
        Chem.MolToInchiKey(mol),
        Chem.MolToInchiKey(parent).split("-")[0],
        Chem.MolToSmiles(parent, isomericSmiles=True),
    )


def drawing_consistent(structure, drawing):
    if structure is None or drawing is None:
        return False
    plain = [Chem.Mol(m) for m in (structure, drawing)]
    for m in plain:
        Chem.RemoveStereochemistry(m)
    return Chem.MolToInchiKey(plain[0]) == Chem.MolToInchiKey(plain[1]) and structure.HasSubstructMatch(
        drawing, useChirality=True
    )


def identity_row(panel, compound, salt, row, name, smiles, supplied, drawing=None, inchi=""):
    structure = Chem.MolFromSmiles(smiles) if smiles else None
    full, parent, fragment = identifiers(structure)
    drawn, drawn_parent, _ = identifiers(drawing)
    recorded = Chem.InchiToInchiKey(inchi) if inchi else ""
    status, drawing_status = "valid", ""
    if not full or not KEY.fullmatch(supplied or ""):
        status = "missing_or_invalid_structure"
    elif full != supplied or (recorded and full != recorded):
        status = "supplied_key_conflict"
    if panel == "B":
        if full and drawn == full:
            drawing_status = "exact"
        elif drawing_consistent(structure, drawing):
            drawing_status = "consistent_partial_stereo"
        else:
            drawing_status = "unresolved"
            if status == "valid":
                status = "drawing_conflict"
    keys = {k for k in (full, supplied, drawn, recorded) if k and KEY.fullmatch(k)}
    return dict(
        panel=panel,
        compound=compound,
        salt=salt,
        row=row,
        name=name,
        smiles=smiles,
        supplied_key=supplied,
        full=full,
        parent=parent,
        parent_smiles=fragment,
        drawing_key=drawn,
        deposited_inchi_key=recorded,
        possible_keys=keys,
        possible_parents={x for x in (parent, drawn_parent) if x},
        status=status,
        drawing_status=drawing_status,
        measured=0,
    )


def catalog(root, af, bf, measured):
    rows = []
    with rdBase.BlockLogs():
        for r in read_rows(af / "compounds.csv"):
            rows.append(identity_row("A", r["id"], "", r["row"], r["name"], r["smiles"], r["supplied_key"]))
        supplier = Chem.SDMolSupplier(str(source(root, "molecules.sdf")))
        for r in read_rows(bf / "compounds.csv"):
            mol = supplier[int(r["record"]) - 1]
            inchi = mol.GetProp("inchi") if mol is not None and mol.HasProp("inchi") else ""
            if mol is not None and (mol.GetProp("facility_reagent_id"), mol.GetProp("salt_id")) != (
                r["compound"],
                r["salt"],
            ):
                raise ValueError("SDF record identity differs from the parsed catalog")
            rows.append(
                identity_row(
                    "B",
                    r["compound"],
                    r["salt"],
                    r["record"],
                    r["name"],
                    r["smiles"],
                    r["supplied_key"],
                    mol,
                    inchi,
                )
            )
    associated = defaultdict(set)
    for r in rows:
        if r["full"]:
            associated[r["full"]].add(r["parent"])
    grouped = defaultdict(list)
    for r in rows:
        for key in r["possible_keys"]:
            r["possible_parents"].update(associated.get(key) or {key[:14]})
        r["measured"] = int(r["panel"] == "A" and r["compound"] in measured)
        grouped[r["panel"], r["compound"], r["salt"]].append(r)
    for group in grouped.values():
        if len(group) > 1:
            for r in group:
                r["status"] = "ambiguous_catalog_id"
    return rows, grouped


def measured_library(root):
    book = load_workbook(source(root, "mills.xlsx"), read_only=True, data_only=True)
    counts = Counter()
    try:
        for _, r in sheet_dicts(book["Table S3"], 2):
            if (
                r["Library"] == "OKL"
                and r["Compound Concentration (nM)"] == 1000
                and r["qPCR miss"] is False
                and number(r["Percent Control"]) is not None
            ):
                counts[r["HMSLID"]] += 1
    finally:
        book.close()
    return counts


def block_index(source_rows):
    by_key = defaultdict(set)
    for r in source_rows:
        by_key["id", r["compound"]].add(r["compound"])
        for key in r["possible_keys"]:
            by_key["full", key].add(r["compound"])
        for parent in r["possible_parents"]:
            by_key["parent", parent].add(r["compound"])
    return by_key


def overlaps(index, r):
    return set().union(
        *(
            index.get((k, r[v]), set())
            for k, v in (("id", "compound"), ("full", "full"), ("parent", "parent"))
        )
    )


def site_key(s):
    return f"{s['gene']}:{s['ref']}{s['position']}{s['alt']}"


def rank_key(r):
    return Decimal(r["wt_native"]), r["full"], r["compound"]


def decisions(site, evidence, pairs, identities, indexes):
    out = []
    for panel, id_field in (("A", "a_id"), ("B", "b_id")):
        measurements = evidence[site[id_field]]
        multiplicity = Counter(r["compound"] for r in measurements)
        for e in measurements:
            c = e["compound"]
            salt = e["batch"].split("-")[1] if panel == "B" else ""
            found = identities.get((panel, c, salt), [])
            ident = found[0] if len(found) == 1 else {}
            reason = ident.get("status", "ambiguous_or_missing_id")
            if reason == "valid" and multiplicity[c] != 1:
                reason = "ambiguous_measurement"
            p = pairs[panel, e["source"], e["variant_cell"]]
            if p["wt_cell"] != e["wt_cell"] or p["compound"] != c or p["batch"] != e["batch"]:
                raise ValueError("Mismatched native measurement coordinates")
            r = dict(
                site=site_key(site),
                panel=panel,
                reagent=site[id_field],
                compound=c,
                salt=salt,
                batch=e["batch"],
                source=e["source"],
                source_sha256=LOCK[e["source"]]["sha256"],
                wt_cell=e["wt_cell"],
                variant_cell=e["variant_cell"],
                wt_native=p["wt_native"],
                variant_present=1,
                dose_nm=e["dose_nm"],
                state=site["state"],
                screen_id=e["screen_id"],
                release=e["release"],
                stock_id=e["stock_id"],
                full=ident.get("full", ""),
                parent=ident.get("parent", ""),
                identity_row=ident.get("row", ""),
                purchase="eligible" if reason == "valid" else reason,
            )
            for scope in ("measured", "catalog"):
                matched = overlaps(indexes[scope], r) if panel == "B" else set()
                r[scope + "_matches"] = "|".join(sorted(matched))
                r[scope + "_target"] = (
                    "not_target_panel"
                    if panel == "A"
                    else r["purchase"]
                    if reason != "valid"
                    else "source_overlap"
                    if matched
                    else "eligible"
                )
            out.append(r)
    for field in ("purchase", "measured_target", "catalog_target"):
        seen = set()
        for r in sorted((v for v in out if v[field] == "eligible"), key=rank_key):
            key = (r["panel"], r["parent"])
            if key in seen:
                r[field] = "duplicate_parent"
            seen.add(key)
    return out


def run(root):
    af, bf = (current(root, n) for n in ("mills", "harvard"))
    measured = measured_library(root)
    rows, identities = catalog(root, af, bf, measured)
    a = [r for r in rows if r["panel"] == "A"]
    if set(measured) - {r["compound"] for r in a}:
        raise ValueError("Measured source identity missing from Mills S1")
    evidence = defaultdict(list)
    for r in read_rows(current(root, "reagents") / "evidence.csv"):
        evidence[r["id"]].append(r)
    used_b = {
        (r["compound"], r["batch"].split("-")[1])
        for groups in evidence.values()
        for r in groups
        if r["panel"] == "B"
    }
    # A consistent common HMS ID should resolve to the same parent, even if salt forms differ.
    for b in (r for r in rows if r["panel"] == "B" and (r["compound"], r["salt"]) in used_b):
        for src in identities.get(("A", b["compound"], ""), []):
            if src["possible_parents"].isdisjoint(b["possible_parents"]):
                src["status"] = b["status"] = "cross_panel_id_conflict"
                src["possible_keys"].update(b["possible_keys"])
                src["possible_parents"].update(b["possible_parents"])
    indexes = dict(measured=block_index([r for r in a if r["measured"]]), catalog=block_index(a))
    pairs = {
        (panel, r["source"], r["variant_cell"]): r
        for panel, f in (("A", af), ("B", bf))
        for r in read_rows(f / "pairs.csv")
    }
    sites = list(read_rows(current(root, "select") / "selection.csv"))
    total = Counter()
    with stage(root, "chemistry") as (masked, _, counts):
        with table(masked / "identities.csv", IDENTITY) as out:
            for r in rows:
                out.writerow(r | {k: "|".join(sorted(r[k])) for k in ("possible_keys", "possible_parents")})
        with table(masked / "measured.csv", "compound native_numeric_rows") as out:
            out.writerows(dict(compound=k, native_numeric_rows=v) for k, v in sorted(measured.items()))
        with table(masked / "menu.csv", MENU) as out:
            for s in sites:
                if s["status"] == "pass":
                    for r in decisions(s, evidence, pairs, identities, indexes):
                        out.writerow(r)
                        for field in ("purchase", "measured_target", "catalog_target"):
                            total["/".join((r["panel"], field, r[field]))] += 1
        counts.update(
            measured_a_ids=len(measured),
            catalog_a_ids=len(a),
            measured_b_ids=len({k for k, s in used_b}),
            measured_a_conflicts=sum(r["status"] != "valid" for r in a if r["measured"]),
            measured_b_conflicts=sum(
                r["status"] != "valid"
                for r in rows
                if r["panel"] == "B" and (r["compound"], r["salt"]) in used_b
            ),
        )
        counts["measured_b_drawings_with_partial_stereo"] = sum(
            r["drawing_status"] == "consistent_partial_stereo"
            for r in rows
            if r["panel"] == "B" and (r["compound"], r["salt"]) in used_b
        )
        summary = dict(
            counts=dict(counts),
            decisions=dict(total),
            rdkit=rdBase.rdkitVersion,
            inchi=Chem.inchi.GetInchiVersion(),
            input_sha256={
                n: digest(f)
                for n, f in (
                    ("selected", current(root, "select") / "selection.csv"),
                    ("evidence", current(root, "reagents") / "evidence.csv"),
                    ("a_pairs", af / "pairs.csv"),
                    ("b_pairs", bf / "pairs.csv"),
                )
            },
        )
        save_json(masked / "summary.json", summary)
    return summary
