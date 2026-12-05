"""Independent parsing of redacted native records. This module receives no scoring-store path."""

from collections import Counter, defaultdict
from decimal import Decimal, InvalidOperation
from itertools import groupby
import csv
import re

from rdkit import Chem, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize as standard

from .storage import read_rows


def numeric_dose(row):
    unit = row["unit"].strip().replace("µ", "u").replace("μ", "u")
    try:
        return unit in ("uM", "nM") and Decimal(row["dose"]) * (1000 if unit == "uM" else 1) == 1000
    except InvalidOperation:
        return False


def native_pairs(folder, reagent_records):
    measured = Counter()
    panels = {}
    for panel, file in (("A", "a.csv"), ("B", "b.csv")):
        specs = [r for r in reagent_records if r["panel"] == panel]
        known = {r[key]: r["gene"] for r in specs for key in ("wt_id", "variant_id")}
        mutant = {r["variant_id"] for r in specs}
        bucket = defaultdict(lambda: defaultdict(list))
        for r in read_rows(folder / file):
            if r["present"] != "1" or r["flagged"] != "0" or not numeric_dose(r):
                continue
            label = r["protein"]
            if panel == "A":
                if r["library"] != "OKL":
                    continue
                measured[r["compound"]] += 1
                if known.get(label) != r["reported_gene"] or r["mutation_flag"] != str(label in mutant):
                    continue
            if label in known:
                bucket[(r["file"], r["batch"], r["compound"])][label].append(r)
        for v in specs:
            cells = []
            for (file, batch, c), labels in bucket.items():
                wt, var = labels[v["wt_id"]], labels[v["variant_id"]]
                if len(wt) == len(var) == 1:
                    if not wt[0]["wt_value"] or var[0]["wt_value"]:
                        raise ValueError(f"Native mask failed for {panel}, {v['variant']}, {file}, {c}")
                    cells.append(
                        dict(
                            panel=panel,
                            compound=c,
                            batch=batch,
                            source=file,
                            wt_cell=wt[0]["cell"],
                            variant_cell=var[0]["cell"],
                            wt_native=wt[0]["wt_value"],
                        )
                    )
            panels[v["id"]] = cells
    return panels, measured


def choose_sites(info, cells):
    def unique_id_counts(rows):
        return {k for k, v in Counter(r["compound"] for r in rows).items() if v == 1}

    widths = {k: unique_id_counts(rows) for k, rows in cells.items()}
    valid = [r for r in info if r["status"] == "resolved"]
    by_site = lambda r: (r["gene"], r["canonical_accession"], r["ref"], int(r["position"]))
    b = [r for r in valid if r["panel"] == "B"]
    sites = []
    for loc, all_a in groupby(sorted((r for r in valid if r["panel"] == "A"), key=by_site), by_site):
        aa = [r for r in all_a if widths[r["id"]]]
        if not aa:
            continue
        width = max(len(widths[r["id"]]) for r in aa)
        best = [r for r in aa if len(widths[r["id"]]) == width]
        preferred = [r for r in best if r["state"] != "phosphorylated"] or best
        a = min(preferred, key=lambda r: (r["mutation"], r["variant"], r["id"]))
        match = [r for r in b if by_site(r) == loc and all(r[k] == a[k] for k in ("alt", "state", "dose_nm"))]
        if len(match) != 1 or len(widths[a["id"]] & widths[match[0]["id"]]) < 2:
            continue
        sites.append((a, match[0]))
    return sites


def catalytic_positions(folder):
    norm = lambda v: re.sub("[^A-Z0-9]", "", v.upper())

    def drug(v):
        v = v.strip().lower()
        return {"barcitinib": "baricitinib", "vandetanib-final": "vandetanib"}.get(v, v)

    drugs = {drug(r["name"]) for r in read_rows(folder / "kir_drugs.csv")}

    def matrix(sn):
        with (folder / f"kir{sn}.csv").open(encoding="utf-8", newline="") as stream:
            reader = csv.reader(stream)
            head = list(map(norm, next(reader)[1:]))
            rows = list(reader)
        identifiers = Counter(drug(r[0]) for r in rows)
        return {
            name: {
                drug(row[0])
                for row in rows
                if drug(row[0]) in drugs and identifiers[drug(row[0])] == 1 and len(row) > j and row[j] == "1"
            }
            for j, name in enumerate(head, 1)
            if name and head.count(name) == 1
        }

    wtmat, mutmat = matrix(4), matrix(13)

    def metadata(file):
        for row in read_rows(folder / file):
            yield {k: v.strip() for k, v in row.items()}

    wild = list(metadata("kir2.csv"))
    ref = set()
    for var in metadata("kir11.csv"):
        raw = var["name"].strip()
        mutation = var["mutation"].strip().upper()
        suffix = re.fullmatch(r"(.+?)\s*\(([ACDEFGHIKLMNPQRSTVWY]\d+[ACDEFGHIKLMNPQRSTVWY])\)", raw, re.I)
        if not suffix or suffix[2].upper() != mutation or mutation[0] == mutation[-1]:
            continue
        pos = int(mutation[1:-1])
        candidates = [w for w in wild if w["name"] and w["gene"] == var["gene"] and w["gene"]]
        if not candidates:
            candidates = [
                w
                for w in wild
                if w["gene"] and w["accession"] == var["accession"] and norm(w["name"]) == norm(var["gene"])
            ]
        candidates = [
            w for w in candidates if norm(suffix[1]) in {norm(x) for x in [w["name"], *w["name"].split("/")]}
        ]
        if len(candidates) != 1:
            continue
        wt = candidates[0]
        if wt["accession"] and var["accession"] and wt["accession"] != var["accession"]:
            continue
        intervals = [re.search(r"\baa\s*(\d+)\s*[-–]\s*(\d+|end)", r["clone"], re.I) for r in (wt, var)]
        if any(m and (int(m[1]) > pos or (m[2].lower() != "end" and int(m[2]) < pos)) for m in intervals):
            continue
        if len(wtmat.get(norm(wt["name"]), set()) & mutmat.get(norm(raw), set())) >= 5:
            ref.add((wt["gene"].strip(), mutation[0], str(pos)))
    return ref


def keys(mol):
    if mol is None or mol.GetNumAtoms() == 0:
        return "", ""
    return Chem.MolToInchiKey(mol), Chem.MolToInchiKey(standard.FragmentParent(mol)).partition("-")[0]


def structures(folder, sdf, measured, used_b):
    rows = []
    for r in read_rows(folder / "s1.csv"):
        rows.append(("A", r["compound"], "", r["row"], r["smiles"], r["key"], None, ""))
    # Parse MDL records and their property fields directly, separately from SDMolSupplier.
    text = sdf.read_text(encoding="utf-8").replace("\r\n", "\n")
    chunks = text.split("$$$$\n")
    for n, chunk in enumerate(chunks, 1):
        if not chunk.strip():
            continue
        props = dict(re.findall(r"^>\s*<([^>]+)>[^\n]*\n([^\n]*)", chunk, re.M))
        block = chunk.partition("M  END")[0] + "M  END\n"
        rows.append(
            (
                "B",
                props["facility_reagent_id"],
                props["salt_id"],
                str(n),
                props["smiles"],
                props["inchi_key"],
                block,
                props.get("inchi", ""),
            )
        )
    result = {}
    associated = defaultdict(set)
    for panel, c, salt, n, smi, supplied, block, inchi in rows:
        mol = Chem.MolFromSmiles(smi) if smi else None
        full, parent = keys(mol)
        drawing = Chem.MolFromMolBlock(block) if block else None
        drawn, dp = keys(drawing)
        annotated = Chem.InchiToInchiKey(inchi) if inchi else ""
        status = "valid"
        if not full or not re.fullmatch("[A-Z]{14}-[A-Z]{10}-[A-Z]", supplied):
            status = "missing_or_invalid_structure"
        elif supplied != full or (annotated and annotated != full):
            status = "supplied_key_conflict"
        if panel == "B" and full != drawn and status == "valid":
            # Only unspecified stereo in an otherwise compatible drawing is permissible.
            if mol is None or drawing is None:
                status = "drawing_conflict"
            else:
                copies = [Chem.Mol(v) for v in (mol, drawing)]
                for v in copies:
                    Chem.RemoveStereochemistry(v)
                if Chem.MolToInchiKey(copies[0]) != Chem.MolToInchiKey(
                    copies[1]
                ) or not mol.HasSubstructMatch(drawing, useChirality=True):
                    status = "drawing_conflict"
        ident = (panel, c, salt)
        result.setdefault(ident, []).append(
            dict(
                row=n,
                full=full,
                parent=parent,
                status=status,
                keys={
                    v
                    for v in (full, drawn, supplied, annotated)
                    if re.fullmatch("[A-Z]{14}-[A-Z]{10}-[A-Z]", v or "")
                },
                parents={v for v in (parent, dp) if v},
            )
        )
        if full:
            associated[full].add(parent)
    for group in result.values():
        for ident in group:
            for key in ident["keys"]:
                ident["parents"] |= associated.get(key, {key[:14]})
            if len(group) > 1:
                ident["status"] = "ambiguous_catalog_id"
    for c, salt in used_b:
        for b in result.get(("B", c, salt), []):
            for a in result.get(("A", c, ""), []):
                if not b["parents"] & a["parents"]:
                    b["status"] = a["status"] = "cross_panel_id_conflict"
                    a["keys"] |= b["keys"]
                    a["parents"] |= b["parents"]
    return result


def reconstruct(folder, sdf, info):
    pairs, measured = native_pairs(folder, info)
    selected = choose_sites(info, pairs)
    refs = catalytic_positions(folder)
    used = {
        (r["compound"], r["batch"].split("-")[1])
        for rows in pairs.values()
        for r in rows
        if r["panel"] == "B"
    }
    with rdBase.BlockLogs():
        catalog = structures(folder, sdf, measured, used)
    all_a = [(c, entry) for (p, c, salt), items in catalog.items() if p == "A" for entry in items]
    menus, results, lists = {}, {}, {}
    for a, b in selected:
        site = f"{a['gene']}:{a['ref']}{a['position']}{a['alt']}"
        split = "development" if (a["gene"], a["ref"], a["position"]) in refs else "test"
        site_rows = []
        for reagent in (a, b):
            panel = reagent["panel"]
            native = pairs[reagent["id"]]
            n = Counter(r["compound"] for r in native)
            for row in native:
                c = row["compound"]
                salt = row["batch"].split("-")[1] if panel == "B" else ""
                entries = catalog.get((panel, c, salt), [])
                ident = (
                    entries[0]
                    if len(entries) == 1
                    else {"status": "ambiguous_or_missing_id", "parent": "", "full": ""}
                )
                status = ident["status"]
                purchase = (
                    "eligible"
                    if status == "valid" and n[c] == 1
                    else ("ambiguous_measurement" if status == "valid" else status)
                )
                r = row | dict(full=ident["full"], parent=ident["parent"], purchase=purchase)
                for scope in ("measured", "catalog"):
                    blocked = (
                        {
                            cid
                            for cid, x in all_a
                            if (scope == "catalog" or cid in measured)
                            and (c == cid or r["full"] in x["keys"] or r["parent"] in x["parents"])
                        }
                        if panel == "B"
                        else set()
                    )
                    r[scope + "_target"] = (
                        "not_target_panel"
                        if panel == "A"
                        else purchase
                        if purchase != "eligible"
                        else "source_overlap"
                        if blocked
                        else "eligible"
                    )
                    r[scope + "_matches"] = "|".join(sorted(blocked))
                site_rows.append(r)
        order = lambda r: (Decimal(r["wt_native"]), r["full"], r["compound"])
        for field in ("purchase", "measured_target", "catalog_target"):
            groups = defaultdict(list)
            for r in site_rows:
                if r[field] == "eligible":
                    groups[r["panel"], r["parent"]].append(r)
            for grp in groups.values():
                for r in sorted(grp, key=order)[1:]:
                    r[field] = "duplicate_parent"
        for r in site_rows:
            menus[site, r["panel"], r["source"], r["variant_cell"]] = r
        buys = {
            p: {
                (r["compound"], r["parent"])
                for r in site_rows
                if r["panel"] == p and r["purchase"] == "eligible"
            }
            for p in ("A", "B")
        }
        for scope in ("measured", "catalog"):
            candidates = sorted([r for r in site_rows if r[scope + "_target"] == "eligible"], key=order)
            anchors = len(buys["A"] & buys["B"])
            limits = [
                (anchors, 2, "fewer_than_two_identity_anchors"),
                (len(buys["A"]), 2, "fewer_than_two_a_purchases"),
                (len(buys["B"]), 2, "fewer_than_two_b_purchases"),
                (len(candidates), 6, "fewer_than_six_b_only_parents"),
            ]
            reason = "|".join(reason for n, minimum, reason in limits if n < minimum) or "eligible"
            results[scope, site] = (split, reason, len(buys["A"]), len(buys["B"]), len(candidates), anchors)
            lists[scope, site] = (
                [
                    (
                        r["compound"],
                        r["full"],
                        r["parent"],
                        Decimal(r["wt_native"]),
                        r["source"],
                        r["batch"],
                        r["wt_cell"],
                        r["variant_cell"],
                    )
                    for r in candidates[:6]
                ]
                if reason == "eligible"
                else []
            )
    return measured, pairs, refs, catalog, menus, results, lists
