"""Project native cells into identities, presence flags and documented WT values for parser two."""

import csv
import re
from openpyxl import load_workbook
from openpyxl.utils import get_column_letter
import xlrd

from .storage import LOCK, current, number, read_rows, sheet_dicts, source, table

FIELDS = "panel file cell compound batch protein reported_gene mutation_flag library dose unit flagged present wt_value"


def hms(value):
    return "HMSL" + str(value).strip().removesuffix(".0").removeprefix("HMSL")


def project(root, folder):
    info = list(read_rows(current(root, "reagents") / "reagents.csv"))
    wt_a = {r["wt_id"] for r in info if r["panel"] == "A"}
    wt_b = {r["wt_id"] for r in info if r["panel"] == "B"}
    a_book = load_workbook(source(root, "mills.xlsx"), read_only=True, data_only=True)
    try:
        a_wt = {
            r["DiscoveRx Gene Symbol"]
            for _, r in sheet_dicts(a_book["Table S2"], 2)
            if r["Wildtype or mutant"] == "WT"
        } & wt_a
        with table(folder / "a.csv", FIELDS) as out:
            for n, r in sheet_dicts(a_book["Table S3"], 2):
                v = number(r["Percent Control"])
                raw_mutant = r["Is mutant"]
                label = r["DiscoveRx Gene Symbol"]
                out.writerow(
                    dict(
                        panel="A",
                        file="mills.xlsx",
                        cell=f"Table S3!L{n}",
                        compound=r["HMSLID"],
                        batch="",
                        protein=label,
                        reported_gene=r["HGNC Symbol"],
                        mutation_flag=raw_mutant,
                        library=r["Library"],
                        dose=r["Compound Concentration (nM)"],
                        unit="nM",
                        flagged=int(r["qPCR miss"] is not False),
                        present=int(v is not None),
                        wt_value=v if label in a_wt and raw_mutant is False else "",
                    )
                )
        with table(folder / "s1.csv", "compound name smiles key row") as out:
            for n, r in sheet_dicts(a_book["Table S1"], 2):
                out.writerow(
                    dict(compound=r["HMSLID"], name=r["Name"], smiles=r["Smiles"], key=r["Inchi Key"], row=n)
                )
    finally:
        a_book.close()
    book = load_workbook(source(root, "proteins.xlsx"), read_only=True, data_only=True)
    try:
        b_wt = {
            r["PP_LINCS_ID"]
            for _, r in sheet_dicts(book["HMS-LINCS Kinases"], 2)
            if r["PP_Source_Organism"] == "Homo sapiens"
            and r["PP_Provider"] == "KINOMEscan"
            and not r["PP_Mutation"]
            and not re.search(r"\([A-Z]\d+[A-Z]\)", r["PP_Name"] or "")
            and (
                str(r["PP_Protein_Form"]).lower().startswith("wild type")
                or (not r["PP_Protein_Form"] and r["PP_Name"] == r["PP_Gene_Symbol"])
            )
        } & wt_b
    finally:
        book.close()
    with table(folder / "b.csv", FIELDS) as out:
        for path in sorted(k for k in LOCK if k.startswith("kinomescan/")):
            book = xlrd.open_workbook(source(root, path), on_demand=True)
            try:
                s = book.sheet_by_name("Data")
                h = {v: i for i, v in enumerate(s.row_values(0))}
                if "% Control" not in h:
                    continue
                col = get_column_letter(h["% Control"] + 1)
                for i in range(1, s.nrows):
                    r = s.row_values(i)
                    v = number(r[h["% Control"]])
                    protein = hms(r[h["Protein"]])
                    batch = str(r[h["Small Molecule Batch"]]).strip()
                    out.writerow(
                        dict(
                            panel="B",
                            file=path,
                            cell=f"Data!{col}{i + 1}",
                            compound=hms(batch.split("-")[0]),
                            batch=batch,
                            protein=protein,
                            dose=r[h["Assay compound conc"]],
                            unit=r[h["Conc unit"]],
                            flagged=int(bool(r[h["Control Type"]] or r[h["Exclude"]])),
                            present=int(v is not None),
                            wt_value=v if protein in b_wt else "",
                        )
                    )
            finally:
                book.release_resources()
    project_catalytic(root, folder)


def project_catalytic(root, folder):
    """Catalytic membership depends only on exact-cell availability."""
    book = load_workbook(source(root, "kirhub.xlsx"), read_only=True, data_only=True)
    try:
        with table(folder / "kir_drugs.csv", "name") as out:
            for _, r in sheet_dicts(book["Table S1"], 12):
                if r["Drugs"]:
                    out.writerow({"name": r["Drugs"]})
        for sn, header in (("2", 24), ("11", 27)):
            with table(folder / ("kir" + sn + ".csv"), "name gene accession clone mutation") as out:
                for _, r in sheet_dicts(book["Table S" + sn], header):
                    out.writerow(
                        dict(
                            name=r["RBC Name"],
                            gene=r["HUGO symbol"],
                            accession=r["Protein Accession #"],
                            clone=r["Clone"],
                            mutation=r.get("Mutation", ""),
                        )
                    )
        for sn, header in (("4", 9), ("13", 8)):
            values = book["Table S" + sn].iter_rows(min_row=header, values_only=True)
            with (folder / ("kir" + sn + ".csv")).open("w", encoding="utf-8", newline="") as stream:
                out = csv.writer(stream)
                out.writerow(next(values))
                for row in values:
                    out.writerow([row[0], *(int(number(v) is not None) for v in row[1:])])
    finally:
        book.close()
