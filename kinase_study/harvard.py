"""Read the Harvard LINCS native BIFF workbooks and original dictionaries."""
from collections import defaultdict
import re
import xlrd
from openpyxl import load_workbook
from openpyxl.utils import get_column_letter
from .storage import LOCK, SUB, number, pair_tables, sheet_dicts, source, stage, table


def catalog(path, out):
    identities = defaultdict(list)
    for n,record in enumerate(path.read_text(encoding="utf-8", errors="strict").split("$$$$"),1):
        if not record.strip():
            continue
        props = dict(re.findall(r"^>\s*<([^>]+)>[^\n]*\n([^\n]*)",record,re.M))
        cid,salt = props.get("facility_reagent_id",""),props.get("salt_id","")
        if cid and salt:
            identities[cid,salt].append(n)
        out.writerow(dict(record=n,compound=cid,salt=salt,name=props.get("chemical_name",""),
                          smiles=props.get("smiles",""),supplied_key=props.get("inchi_key","")))
    return identities


def protein_id(value):
    if isinstance(value,float) and value.is_integer():
        value = str(int(value))
    return "HMSL"+str(value).strip().removeprefix("HMSL")


def run(root, *, dose_um=1):
    if dose_um not in (1, 10):
        raise ValueError("Expected the registered 1 or 10 micromolar condition")
    name = "harvard" if dose_um == 1 else "harvard_10um"
    with stage(root,name) as (masked,vault,counts):
        with table(masked/"compounds.csv","record compound salt name smiles supplied_key") as out:
            structures = catalog(source(root,"molecules.sdf"),out)
        proteins = defaultdict(list)
        book = load_workbook(source(root,"proteins.xlsx"), read_only=True,data_only=True)
        try:
            for n,r in sheet_dicts(book["HMS-LINCS Kinases"],2):
                proteins[r["PP_LINCS_ID"]].append(r)
                counts["protein_dictionary_rows"] += 1
        finally:
            book.close()
        counts["structure_keys"] = len(structures)
        with pair_tables(masked,vault,counts) as out, table(masked/"files.csv","file facility title release updated endpoint rows") as files:
            for file in sorted(k for k in LOCK if k.startswith("kinomescan/")):
                workbook = xlrd.open_workbook(source(root,file))
                meta = {
                    row[0].value:row[1].value for row in workbook.sheet_by_name("Meta").get_rows()}
                data = workbook.sheet_by_name("Data")
                headers = data.row_values(0)
                is_binding = all(k in headers for k in ("% Control","Assay compound conc","Conc unit"))
                files.writerow(dict(file=file,facility=meta["Facility ID"],title=meta["Title"],
                                    release=meta.get("Date Publicly Available"),updated=meta.get("Most Recent Update"),
                                    endpoint="percent_control" if is_binding else "other",rows=data.nrows-1))
                counts["files"] += 1
                counts["data_rows"] += data.nrows-1
                if not is_binding:
                    counts["other_endpoint_rows"] += data.nrows-1
                    continue
                counts["percent_control_files"] += 1
                counts["percent_control_rows"] += data.nrows-1
                records = []
                column = get_column_letter(headers.index("% Control")+1)
                for i in range(1,data.nrows):
                    r = dict(zip(headers,data.row_values(i)))
                    cell = f"Data!{column}{i+1}"
                    dose = number(r["Assay compound conc"])
                    unit = str(r["Conc unit"]).strip().replace("μ","u").replace("µ","u")
                    if (dose,unit) not in ((dose_um,"uM"),(1000*dose_um,"nM")):
                        out.exclude(file,cell,"dose")
                        continue
                    counts["at_dose"] += 1
                    value = number(r["% Control"])
                    if value is None or r["Control Type"] or r["Exclude"]:
                        out.exclude(file,cell,"flag_or_missing")
                        continue
                    batch = str(r["Small Molecule Batch"]).strip()
                    parts = batch.split("-")
                    if len(parts)!=3 or len(structures.get((protein_id(parts[0]),parts[1]),[]))!=1:
                        out.exclude(file,cell,"compound_batch_identity")
                        continue
                    cid = protein_id(parts[0])
                    match = proteins.get(protein_id(r["Protein"]),[])
                    if len(match)!=1:
                        out.exclude(file,cell,"protein_id")
                        continue
                    protein = match[0]
                    label,gene = protein["PP_Name"],protein["PP_Gene_Symbol"]
                    # Three KINOMEscan names explicitly identify nonhuman reagents even
                    # though the dictionary's organism field says Homo sapiens.
                    nonhuman_label = label and label.endswith(("(P.falciparum)", "(M.tuberculosis)"))
                    if not label or not gene or nonhuman_label or protein["PP_Source_Organism"] != "Homo sapiens":
                        out.exclude(file,cell,"organism_or_gene")
                        continue
                    state = protein["PP_Phosphorylation_State"] or "unspecified"
                    if gene=="ABL1" and state!="phosphorylated":
                        out.exclude(file,cell,"state")
                        continue
                    mutation = (protein["PP_Mutation"] or "").strip()
                    if mutation:
                        marker = f"({mutation})"
                        if not re.fullmatch(SUB,mutation) or marker not in label:
                            out.exclude(file,cell,"non_single_or_unresolved")
                            continue
                        wt = label.replace(marker,"",1)
                    else:
                        form = protein["PP_Protein_Form"]
                        if not str(form).lower().startswith("wild type") and (form or label != gene):
                            out.exclude(file,cell,"unresolved_wt")
                            continue
                        wt = label
                    records.append(dict(batch=batch,compound=cid,label=label,gene=gene,state=state,
                                        mutation=mutation,wt=wt,cell=cell,value=value))
                out.flush(file,records)
    return counts
