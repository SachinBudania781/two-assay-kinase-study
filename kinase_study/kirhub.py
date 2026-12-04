"""Build a catalytic reference using identity and cell availability, without exporting activities."""
from collections import defaultdict
import re
from openpyxl import load_workbook
from openpyxl.utils import get_column_letter
from .storage import SUB, number, sheet_dicts, source, stage, table


def key(text):
    return re.sub(r"[^A-Z0-9]", "", str(text or "").upper())


def drug_key(text):
    # Two S1 names differ from the names printed in both S4 and S13.
    name = str(text or "").strip().casefold()
    return {"vandetanib-final": "vandetanib", "barcitinib": "baricitinib"}.get(name, name)


def matrix(sheet, header, compounds):
    cols = defaultdict(list)
    rows = iter(sheet.iter_rows(min_row=header,values_only=True))
    for j,name in enumerate(next(rows)[1:],2):
        if name:
            cols[key(name)].append((j,name))
    drugs = defaultdict(list)
    for i,row in enumerate(rows,header+1):
        drug = drug_key(row[0])
        if drug in compounds:
            drugs[drug].append((i,row))
    return cols,{drug: entries[0] for drug,entries in drugs.items() if len(entries)==1}


def covers(clone,position):
    limits = re.search(r"\baa\s*(\d+)\s*[-–]\s*(\d+|end)",str(clone or ""),re.I)
    return not limits or (position>=int(limits[1]) and
                          (limits[2].lower()=="end" or position<=int(limits[2])))


def run(root):
    with stage(root,"kirhub") as (masked,vault,counts):
        book = load_workbook(source(root,"kirhub.xlsx"),read_only=True,data_only=True)
        try:
            drugs = {drug_key(r["Drugs"]) for _,r in sheet_dicts(book["Table S1"],12) if r["Drugs"]}
            wc,wd = matrix(book["Table S4"],9,drugs)
            mc,md = matrix(book["Table S13"],8,drugs)
            both = sorted(wd.keys() & md.keys())
            counts.update(s1_compounds=len(drugs),joint_compounds=len(both),s4_drugs=len(wd),s13_drugs=len(md))
            wild = defaultdict(list)
            for i,r in sheet_dicts(book["Table S2"],24):
                if r["HUGO symbol"] and r["RBC Name"]:
                    wild[str(r["HUGO symbol"]).strip()].append((i,r))
                    counts["s2_reagents"] += 1
            positions=set()
            with table(masked/"variants.csv","gene ref position alt reagent wt s2_row s11_row wt_clone variant_clone wt_accession variant_accession exact_compounds") as out, table(masked/"evidence.csv","gene mutation drug wt_cell mutant_cell") as evidence, table(masked/"exclusions.csv","s11_row reagent reason") as exclusions:
                for i,r in sheet_dicts(book["Table S11"],27):
                    name = str(r["RBC Name"] or "").strip()
                    gene = str(r["HUGO symbol"] or "").strip()
                    if not name:
                        continue
                    counts["s11_reagents"] += 1
                    mutation = str(r["Mutation"] or "").strip().upper()
                    match = re.fullmatch(r"(.+?)\s*\(("+SUB+r")\)",name,re.I)
                    reason = None
                    if not match or mutation!=match[2].upper() or mutation[0]==mutation[-1]:
                        reason="non_single_or_unresolved"
                    else:
                        pos = int(mutation[1:-1])
                        backbone = key(match[1])
                        candidates = wild.get(gene, [])
                        if not candidates:
                            candidates = [(n,w) for records in wild.values() for n,w in records
                                          if w["Protein Accession #"] == r["Protein Accession #"]
                                          and key(w["RBC Name"]) == key(gene)]
                        wt = [(n,w) for n,w in candidates if backbone in
                              {key(x) for x in [w["RBC Name"], *str(w["RBC Name"]).split("/")]}]
                        if len(wt)!=1:
                            reason="missing_or_ambiguous_wt_metadata"
                        elif len(mc[key(name)])!=1 or len(wc[key(wt[0][1]["RBC Name"])])!=1:
                            reason="missing_or_ambiguous_matrix_column"
                        else:
                            n,w = wt[0]
                            gene = str(w["HUGO symbol"]).strip()
                            # A named human gene plus matched reagent backbone is mandatory.
                            # Conflicting deposited accessions or bounds exclude the comparison.
                            acc1,acc2 = (str(t["Protein Accession #"] or "").strip() for t in (w,r))
                            if (acc1 and acc2 and acc1!=acc2) or not all(covers(t["Clone"],pos) for t in (w,r)):
                                reason="incompatible_construct"
                            else:
                                a,b=wc[key(w["RBC Name"])][0][0],mc[key(name)][0][0]
                                hits=[d for d in both if number(wd[d][1][a-1]) is not None and number(md[d][1][b-1]) is not None]
                                if len(hits)<5:
                                    reason="insufficient_exact_compounds"
                                else:
                                    positions.add((gene,mutation[0],pos))
                                    counts["eligible_variants"] += 1
                                    out.writerow(dict(gene=gene,ref=mutation[0],position=pos,alt=mutation[-1],
                                        reagent=name,wt=w["RBC Name"],s2_row=n,s11_row=i,wt_clone=w["Clone"],
                                        variant_clone=r["Clone"],wt_accession=acc1,variant_accession=acc2,exact_compounds=len(hits)))
                                    for drug in hits:
                                        evidence.writerow(dict(gene=gene,mutation=mutation,drug=drug,
                                            wt_cell=f"Table S4!{get_column_letter(a)}{wd[drug][0]}",
                                            mutant_cell=f"Table S13!{get_column_letter(b)}{md[drug][0]}"))
                    if reason:
                        counts["excluded_"+reason] += 1
                        exclusions.writerow(dict(s11_row=i,reagent=name,reason=reason))
            with table(masked/"reference.csv","gene ref position") as out:
                for gene,ref,pos in sorted(positions):
                    out.writerow(dict(gene=gene,ref=ref,position=pos))
            counts["reference_positions"] = len(positions)
            counts["reference_genes"] = len({g for g,_,_ in positions})
        finally:
            book.close()
    return counts
