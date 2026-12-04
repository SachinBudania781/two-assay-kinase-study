import re
from collections import defaultdict
from openpyxl import load_workbook
from .storage import SUB, number, pair_tables, sheet_dicts, source, stage, table


def run(root):
    file = "mills.xlsx"
    with stage(root, "mills") as (masked, vault, counts):
        book = load_workbook(source(root, file), read_only=True, data_only=True)
        try:
            ids = defaultdict(list)
            with table(masked/"compounds.csv", "id name smiles supplied_key row") as out:
                for n,r in sheet_dicts(book["Table S1"], 2):
                    key = r["HMSLID"]
                    ids[key].append(n)
                    out.writerow(dict(id=key, name=r["Name"], smiles=r["Smiles"], supplied_key=r["Inchi Key"], row=n))
            proteins = defaultdict(list)
            for n,r in sheet_dicts(book["Table S2"],2):
                proteins[r["DiscoveRx Gene Symbol"]].append(r)
            counts.update(s1_rows=sum(map(len,ids.values())),s2_rows=sum(map(len,proteins.values())))
            with pair_tables(masked,vault,counts) as out:
                rows = []
                for n,r in sheet_dicts(book["Table S3"],2):
                    counts["s3_rows"] += 1
                    cell = f"Table S3!L{n}"
                    cid, label = r["HMSLID"], r["DiscoveRx Gene Symbol"]
                    matches = proteins.get(label, [])
                    if r["Library"] != "OKL" or r["Compound Concentration (nM)"] != 1000:
                        out.exclude(file,cell,"library_or_dose")
                        continue
                    counts["at_dose"] += 1
                    v = number(r["Percent Control"])
                    if len(ids.get(cid, [])) != 1 or len(matches) != 1:
                        out.exclude(file,cell,"identity")
                        continue
                    meta = matches[0]
                    gene,kind = meta["HGNC Symbol"], meta["Wildtype or mutant"]
                    if not gene or kind not in ("WT","mut") or (r["Is mutant"] is not (kind == "mut")) or gene != r["HGNC Symbol"]:
                        out.exclude(file,cell,"protein_classification")
                        continue
                    if r["qPCR miss"] is not False or v is None:
                        out.exclude(file,cell,"failed_or_missing")
                        continue
                    sub = re.search(r"\(("+SUB+r")\)",label) if kind=="mut" else None
                    state = next((x for x in ("nonphosphorylated","phosphorylated") if label.endswith("-"+x)), "unspecified")
                    if (kind=="mut" and (not sub or label.count("(")!=1)) or (gene=="ABL1" and state!="phosphorylated"):
                        out.exclude(file,cell,"mutation_or_state")
                        continue
                    rows.append(dict(batch="",compound=cid,gene=gene,state=state,label=label,
                                     mutation=sub[1] if sub else "", wt=label[:sub.start()]+label[sub.end():] if sub else label,
                                     cell=cell,value=v))
                out.flush(file,rows)
        finally:
            book.close()
    return counts
