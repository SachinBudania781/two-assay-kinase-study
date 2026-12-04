"""Choose one Mills reagent per canonical residue, then apply the Harvard identity checks."""
from collections import Counter, defaultdict

from .storage import current, digest, read_rows, save_json, stage, table

CANDIDATE_FIELDS = "gene accession ref position alt state variant a_id width rank disposition"
SITE_FIELDS = ("gene accession ref position alt state variant a_id a_width b_id b_width "
               "candidate_count tied_at_maximum anchor_count status")
ANCHOR_FIELDS = "gene position a_id b_id compound a_source a_wt_cell a_variant_cell b_source b_batch b_wt_cell b_variant_cell"


def menus(evidence):
    grouped = defaultdict(lambda: defaultdict(list))
    for row in evidence:
        grouped[row["id"]][row["compound"]].append(row)
    unique = {key: {drug: items[0] for drug, items in drugs.items() if len(items) == 1}
              for key, drugs in grouped.items()}
    duplicates = [(key, drug, rows) for key, drugs in grouped.items()
                  for drug, rows in drugs.items() if len(rows) > 1]
    return unique, duplicates


def order_key(record, width):
    return (-width, record["state"] == "phosphorylated", record["mutation"],
            record["variant"], record["id"])


def choose(reagents, menu, matches):
    residues = defaultdict(list)
    candidates, sites, anchors = [], [], []
    for r in reagents:
        if r["panel"] != "A":
            continue
        row = dict(gene=r["gene"], accession=r["canonical_accession"], ref=r["ref"],
                   position=r["position"], alt=r["alt"], state=r["state"], variant=r["variant"],
                   a_id=r["id"], width=len(menu[r["id"]]))
        if r["status"] != "resolved" or not row["width"]:
            candidates.append(row | dict(rank="", disposition=r["status"] if row["width"] else "empty_source_menu"))
            continue
        residue = (r["gene"], r["canonical_accession"], r["ref"], int(r["position"]))
        residues[residue].append((order_key(r,row["width"]), row))

    for residue, entries in sorted(residues.items()):
        ordered = [row for _,row in sorted(entries, key=lambda item:item[0])]
        winner = ordered[0]
        for rank, row in enumerate(ordered, 1):
            candidates.append(row | dict(rank=rank, disposition="selected" if rank==1 else "lower_source_rank"))
        a_id = winner["a_id"]
        links = matches[a_id]
        site = {k:winner[k] for k in ("gene","accession","ref","position","alt","state","variant","a_id")}
        site.update(a_width=winner["width"], candidate_count=len(ordered), b_id="", b_width="", anchor_count=0,
                    tied_at_maximum=sum(r["width"] == winner["width"] for r in ordered))
        if len(links) == 1 and links[0]["status"] == "unique_match":
            b_id = links[0]["b_id"]
            shared = sorted(menu[a_id].keys() & menu[b_id].keys())
            site.update(b_id=b_id, b_width=len(menu[b_id]), anchor_count=len(shared),
                        status="pass" if len(shared) >= 2 else "insufficient_shared_ids")
            for compound in shared:
                a, b = menu[a_id][compound], menu[b_id][compound]
                anchors.append(dict(gene=site["gene"], position=site["position"], a_id=a_id, b_id=b_id,
                    compound=compound, a_source=a["source"], a_wt_cell=a["wt_cell"], a_variant_cell=a["variant_cell"],
                    b_source=b["source"], b_batch=b["batch"], b_wt_cell=b["wt_cell"], b_variant_cell=b["variant_cell"]))
        else:
            site["status"] = "ambiguous_target_match" if len(links) > 1 else (
                links[0]["status"] if links else "missing_target_match")
        sites.append(site)
    return candidates, sites, anchors


def run(root):
    folder = current(root, "reagents")
    reagents = list(read_rows(folder/"reagents.csv"))
    links = defaultdict(list)
    for match in read_rows(folder/"matches.csv"):
        links[match["a_id"]].append(match)
    with stage(root, "select") as (masked, _, counts):
        menu, duplicates = menus(read_rows(folder/"evidence.csv"))
        if set(menu) != {r["id"] for r in reagents}:
            raise ValueError("Measurements do not cover the reagent inventory")
        candidates, sites, anchors = choose(reagents, menu, links)
        with table(masked/"candidates.csv", CANDIDATE_FIELDS) as out:
            out.writerows(candidates)
        with table(masked/"selection.csv", SITE_FIELDS) as out:
            out.writerows(sites)
        with table(masked/"anchors.csv", ANCHOR_FIELDS) as out:
            out.writerows(anchors)
        with table(masked/"ambiguous_compounds.csv","id compound source batch variant_cell wt_cell") as out:
            for key, compound, rows in duplicates:
                for row in rows:
                    out.writerow({k:row[k] for k in ("id","compound","source","batch","variant_cell","wt_cell")})
        passing = [r for r in sites if r["status"] == "pass"]
        counts.update(source_reagents=len(candidates), chosen_residues=len(sites), passing_residues=len(passing),
                      passing_genes=len({r["gene"] for r in passing}), shared_id_site_pairs=len(anchors),
                      distinct_anchor_ids=len({r["compound"] for r in anchors}), ambiguous_reagent_compounds=len(duplicates),
                      residues_tied_at_maximum=sum(r["tied_at_maximum"] > 1 for r in sites))
        summary = dict(counts=dict(counts), selection_status=dict(Counter(r["status"] for r in sites)),
                       source_disposition=dict(Counter(r["disposition"] for r in candidates)),
                       passing_anchor_count_distribution=dict(Counter(r["anchor_count"] for r in passing)),
                       input_sha256={name:digest(folder/name) for name in
                                     ("reagents.csv", "evidence.csv", "matches.csv", "inputs.json")})
        save_json(masked/"summary.json",summary)
    return summary
