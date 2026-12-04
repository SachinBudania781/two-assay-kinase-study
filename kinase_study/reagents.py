"""Resolve measured reagent identities and map their source positions to canonical human proteins."""
import re
from collections import defaultdict
from itertools import groupby
from pathlib import Path

import xlrd
from openpyxl import load_workbook
from openpyxl.utils import get_column_letter

from . import references
from .harvard import protein_id
from .storage import SUB, current, digest, read_rows, save_json, sheet_dicts, source, stage, table

DOSE_NM = 1000
REAGENT_FIELDS = ("panel id gene variant wt mutation state dose_nm variant_id wt_id source_dictionary "
                  "wt_dictionary ensembl canonical_accession entry_version ref position alt variant_refseq wt_refseq "
                  "variant_bounds wt_bounds variant_catalog_row wt_catalog_row status")
EVIDENCE_FIELDS = ("panel id compound source batch variant_cell wt_cell platform release updated screen_id "
                   "dose_nm variant_plate wt_plate variant_well wt_well variant_protein_batch wt_protein_batch "
                   "tracer_id experimental_run_id stock_id")
MATCH_FIELDS = "a_id b_id status"


def grouped(rows, key):
    result = defaultdict(list)
    for row in rows:
        result[row[key]].append(row)
    return result


def dictionary_rows(path, sheet, header):
    book = load_workbook(path, read_only=True, data_only=True)
    try:
        return [row | {"row": n} for n, row in sheet_dicts(book[sheet], header)]
    finally:
        book.close()


def one(records, message):
    if len(records) != 1:
        raise Unresolved(message)
    return records[0]


class Unresolved(ValueError):
    """Native or catalog metadata do not establish a unique reagent identity."""


def project_construct(original, canonical, bounds):
    bounds_match = re.fullmatch(r"([A-Z])(\d+)/([A-Z])(\d+)", bounds or "")
    if not bounds_match:
        raise Unresolved("unresolved_construct_bounds")
    first, start, last, stop = bounds_match.groups()
    start, stop = int(start), int(stop)
    if not 1 <= start <= stop <= len(original) or original[start-1] != first or original[stop-1] != last:
        raise Unresolved("source_construct_bounds_mismatch")
    fragment = original[start-1:stop]
    begin = canonical.find(fragment)
    if begin < 0 or canonical.find(fragment, begin+1) >= 0:
        raise Unresolved("nonunique_or_unmapped_construct_sequence")
    return start, stop, begin + 1


def resolve(info, catalog, canonicals, originals):
    if info["status"]:
        return
    try:
        gene, mutation = info["gene"], info["mutation"]
        if not re.fullmatch(SUB, mutation) or mutation[0] == mutation[-1]:
            raise Unresolved("non_single_substitution")
        if gene == "ABL1" and info["state"] != "phosphorylated":
            raise Unresolved("abl1_state")
        canonical = canonicals.get(gene)
        if not canonical:
            raise Unresolved("missing_canonical_gene")
        if info["ensembl"] and info["ensembl"] not in canonical["gene_ids"]:
            raise Unresolved("source_gene_accession_conflict")
        if info["canonical_accession"] and info["canonical_accession"] != canonical["accession"]:
            raise Unresolved("target_uniprot_accession_conflict")
        info.update(canonical_accession=canonical["accession"], entry_version=canonical["version"])
        pairs = {}
        for role, description in (("variant", f"Mutation ({mutation})"), ("wt", "Wild Type")):
            row = one(catalog[info[role]], "missing_or_ambiguous_catalog_" + role)
            accession, bounds = row["Accession Number"], row["AA Start/Stop"]
            info.update({role+"_refseq": accession, role+"_bounds": bounds, role+"_catalog_row": row["row"]})
            if row["Species"] != "Human" or row["Construct Description"] != description:
                raise Unresolved("catalog_identity_conflict")
            if accession not in originals:
                raise Unresolved("missing_source_reference_sequence")
            pairs[role] = project_construct(originals[accession], canonical["sequence"], bounds)

        pos = int(mutation[1:-1])
        start, stop, first = pairs["variant"]
        if not start <= pos <= stop or originals[info["variant_refseq"]][pos-1] != mutation[0]:
            raise Unresolved("variant_source_residue_mismatch")
        position = first + pos - start
        info.update(ref=mutation[0], position=position, alt=mutation[-1])
        wt_start, wt_stop, wt_first = pairs["wt"]
        if not wt_first <= position < wt_first + wt_stop - wt_start + 1:
            raise Unresolved("wt_construct_outside_site")
        info["status"] = "resolved"
    except Unresolved as error:
        info["status"] = str(error)


def base_info(panel, r, var, wt):
    return dict(panel=panel, id=f"{panel}|{var}|{wt}", gene=r["gene"], variant=r["variant"],
                wt=r["wt"], mutation=r["mutation"], state=r["state"], dose_nm=DOSE_NM,
                variant_id=var, wt_id=wt, source_dictionary="", wt_dictionary="",
                ensembl="", canonical_accession="", status="")


def evidence(panel, id_, r):
    return {key: r[key] for key in ("source", "batch", "compound", "variant_cell", "wt_cell")} | dict(
        panel=panel, id=id_, dose_nm=DOSE_NM, platform="KINOMEscan")


def source_panel(root, folder, output):
    records = dictionary_rows(source(root, "mills.xlsx"), "Table S2", 2)
    lookup = grouped(records, "DiscoveRx Gene Symbol")
    infos = {}
    for r in read_rows(folder / "pairs.csv"):
        info = base_info("A", r, r["variant"], r["wt"])
        if info["id"] not in infos:
            try:
                var = one(lookup[r["variant"]], "ambiguous_source_dictionary")
                wt = one(lookup[r["wt"]], "ambiguous_wt_dictionary")
                info.update(source_dictionary=f"Table S2!A{var['row']}", wt_dictionary=f"Table S2!A{wt['row']}",
                            ensembl=var["Ensembl Gene ID"])
                if (var["HGNC Symbol"] != r["gene"] or wt["HGNC Symbol"] != r["gene"] or
                    var["Ensembl Gene ID"] != wt["Ensembl Gene ID"] or not info["ensembl"] or
                    (var["Wildtype or mutant"], wt["Wildtype or mutant"]) != ("mut", "WT")):
                    raise Unresolved("source_dictionary_conflict")
            except Unresolved as error:
                info["status"] = str(error)
            infos[info["id"]] = info
        if any(infos[info["id"]][key] != r[key] for key in ("gene", "mutation", "state")):
            raise ValueError("Inconsistent metadata for a repeated source reagent")
        output.writerow(evidence("A", info["id"], r) | {"release": "2026-04-30", "screen_id": "Mills OKL S3"})
    return infos


def native_identity(sheet, columns, cell, endpoint_col, batch):
    match = re.fullmatch(r"Data!" + endpoint_col + r"(\d+)", cell)
    if not match:
        raise ValueError(f"Invalid native endpoint coordinate: {cell}")
    i = int(match[1])-1
    def field(name):
        return sheet.cell_value(i, columns[name])
    unit = str(field("Conc unit")).strip().replace("µ", "u").replace("μ", "u")
    if ((field("Assay compound conc"),unit) not in ((1,"uM"), (1000,"nM"))
            or str(field("Small Molecule Batch")).strip() != batch):
        raise ValueError(f"Masked batch or dose differs from native metadata at {cell}")
    return protein_id(field("Protein")), field("Plate"), field("Well")


def target_panel(root, folder, output):
    sheet = "HMS-LINCS Kinases"
    lookup = grouped(dictionary_rows(source(root, "proteins.xlsx"), sheet, 2), "PP_LINCS_ID")
    files = {r["file"]: r for r in read_rows(folder / "files.csv")}
    infos = {}
    rows = sorted(read_rows(folder / "pairs.csv"), key=lambda r: r["source"])
    for name, records in groupby(rows, key=lambda r: r["source"]):
        meta = files[name]
        book = xlrd.open_workbook(source(root, name), on_demand=True)
        try:
            data = book.sheet_by_name("Data")
            cols = {h:i for i,h in enumerate(data.row_values(0))}
            endpoint = get_column_letter(cols["% Control"] + 1)
            for r in records:
                var, vp, vw = native_identity(data, cols, r["variant_cell"], endpoint, r["batch"])
                wt, wp, ww = native_identity(data, cols, r["wt_cell"], endpoint, r["batch"])
                info = base_info("B", r, var, wt)
                var_batch = wt_batch = ""
                try:
                    v = one(lookup[var], "ambiguous_target_dictionary")
                    w = one(lookup[wt], "ambiguous_wt_dictionary")
                    var_batch, wt_batch = v["PP_Batch_ID"], w["PP_Batch_ID"]
                    info.update(source_dictionary=f"{sheet}!A{v['row']}", wt_dictionary=f"{sheet}!A{w['row']}",
                                canonical_accession=v["PP_UniProt_ID"])
                    if ((v["PP_Name"], w["PP_Name"], v["PP_Mutation"]) != (r["variant"], r["wt"], r["mutation"])
                        or w["PP_Mutation"] or not info["canonical_accession"] or
                        w["PP_UniProt_ID"] != info["canonical_accession"] or
                        any(p["PP_Gene_Symbol"] != r["gene"] or p["PP_Source_Organism"] != "Homo sapiens"
                            or p["PP_Provider"] != "KINOMEscan"
                            or (p["PP_Phosphorylation_State"] or "unspecified") != r["state"] for p in (v,w))):
                        raise Unresolved("target_dictionary_conflict")
                except Unresolved as error:
                    info["status"] = str(error)
                if info["id"] in infos and info != infos[info["id"]]:
                    raise ValueError("Inconsistent metadata for a repeated native reagent")
                infos[info["id"]] = info
                output.writerow(evidence("B", info["id"], r) | dict(
                    release=meta["release"], updated=meta["updated"], screen_id=meta["facility"],
                    variant_plate=vp, wt_plate=wp, variant_well=vw, wt_well=ww,
                    variant_protein_batch=var_batch, wt_protein_batch=wt_batch))
        finally:
            book.release_resources()
    return infos


def identity(r):
    return tuple(r[k] for k in ("gene", "canonical_accession", "ref", "position", "alt", "dose_nm", "state"))


def matches(a, b):
    by_identity = defaultdict(list)
    for info in b.values():
        if info["status"] == "resolved":
            by_identity[identity(info)].append(info["id"])
    for v in a.values():
        if v["status"] != "resolved":
            yield dict(a_id=v["id"], b_id="", status=v["status"])
            continue
        targets = sorted(by_identity[identity(v)])
        status = {0:"missing_target_match", 1:"unique_match"}.get(len(targets), "ambiguous_target_match")
        for target in targets or [""]:
            yield dict(a_id=v["id"], b_id=target, status=status)


def run(root):
    canonicals, originals = references.read(root)
    catalog_file = root / "references/raw/constructs.csv"
    catalog = grouped([r | {"row":n} for n,r in enumerate(read_rows(catalog_file), 2)], "DiscoverX Gene Symbol")
    af, bf = current(root, "mills"), current(root, "harvard")
    with stage(root, "reagents") as (masked, _, counts):
        with table(masked/"evidence.csv", EVIDENCE_FIELDS) as evidence_out:
            a = source_panel(root, af, evidence_out)
            b = target_panel(root, bf, evidence_out)
        with table(masked/"reagents.csv", REAGENT_FIELDS) as out:
            for info in sorted([*a.values(), *b.values()], key=lambda v:v["id"]):
                resolve(info, catalog, canonicals, originals)
                out.writerow(info)
                counts[info["panel"]+"_"+info["status"]] += 1
        with table(masked/"matches.csv", MATCH_FIELDS) as out:
            rows = list(matches(a,b))
            out.writerows(rows)
            counts["unique_cross_panel_matches"] = sum(r["status"] == "unique_match" for r in rows)
        counts.update(a_reagents=len(a), b_reagents=len(b))
        inputs = {"mills_pairs": digest(af/"pairs.csv"), "harvard_pairs": digest(bf/"pairs.csv"),
                  "harvard_files": digest(bf/"files.csv"),
                  "native_lock": digest(Path(__file__).with_name("sources.lock.json")),
                  "reference_lock": digest(Path(__file__).with_name("references.lock.json"))}
        save_json(masked/"inputs.json", inputs)
    return dict(counts)
