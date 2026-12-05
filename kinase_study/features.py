"""Build KLIFS structural annotations for the verified, outcome-masked purchase menus."""

from collections import Counter, defaultdict
from itertools import groupby
import gemmi
from rdkit import Chem
from . import references
from .klifs_catalog import verify_catalog
from .model_data import observations
from .storage import digest, save_json, stage, table
from .structure_input import SNAPSHOT, Ineligible, inputs, prepare, profile

FIELDS = (
    "site partition panel compound ligand_key accession position ref alt location klifs_index location_missing "
    "contact_missing direct profile_missing neighborhood_missing partial_pocket partial_site partial_ligand observed_positions "
    "contacts neighbors weighted pdb chain alternate klifs_structure resolution coordinate_sha256 reason"
)
AUDIT = "site gene ligand_key ligand_code pdb chain alternate klifs_structure resolution outcome"


def feature_map(snapshot, raw, canonical, obs):
    genes = defaultdict(dict)
    needed = defaultdict(set)
    sizes = {}
    for r in obs:
        genes[r["gene"]][r["site"]] = int(r["position"])
        needed[r["site"]].add(r["ligand_key"])
        if r["ligand_key"] not in sizes:
            sizes[r["ligand_key"]] = Chem.MolFromSmiles(r["parent_smiles"]).GetNumHeavyAtoms()
    best = {}
    votes = defaultdict(set)
    mapped = defaultdict(lambda: defaultdict(set))
    reasons = defaultdict(set)
    audit = []
    by_pdb = {name[:4]: name for name in snapshot["coordinates"]}
    for pdb, records in groupby(sorted(snapshot["records"], key=lambda r: r["pdb"]), key=lambda r: r["pdb"]):
        name = by_pdb[pdb]
        block = gemmi.cif.read(str(raw / name)).sole_block()
        model = gemmi.make_structure_from_block(block)[0]
        for entry in records:
            g = entry["gene"]
            if canonical[g]["accession"] != entry["accession"]:
                raise ValueError("Changed kinase accession")
            rejection = ""
            try:
                observed, pocket, ligands, complete = prepare(block, model, entry, canonical[g]["sequence"])
            except Ineligible as exc:
                rejection = str(exc)
            if not rejection:
                for idx, (pos, region) in pocket.items():
                    mapped[g][idx].add(pos)
                    for site, position in genes[g].items():
                        if position == pos:
                            votes[site].add((idx, region.rsplit(".", 1)[0]))
            for match in entry["matches"]:
                key = match["key"]
                for site, pos in genes[g].items():
                    if key not in needed[site]:
                        continue
                    why = rejection
                    if not why and pos not in observed:
                        why = "altered_residue_unobserved"
                    if not why and len(ligands[match["code"]]) != 1:
                        why = "ligand_instance_unresolved"
                    row = dict(
                        site=site,
                        gene=g,
                        ligand_key=key,
                        ligand_code=match["code"],
                        pdb=pdb,
                        chain=entry["chain"],
                        alternate=entry["alt"],
                        klifs_structure=entry["id"],
                        resolution=entry["resolution"],
                    )
                    if why:
                        reasons[site, key].add(why)
                        audit.append(row | dict(outcome=why))
                        continue
                    audit.append(row | dict(outcome="qualifies"))
                    priority = (
                        entry["resolution"],
                        pdb,
                        entry["chain"],
                        entry["alt"],
                        entry["id"],
                        match["code"],
                    )
                    if (site, key) in best and priority >= best[site, key][0]:
                        continue
                    ligand = ligands[match["code"]][0]
                    v = profile(pos, observed, pocket, ligand)
                    v.update(
                        partial_site=int(pos not in complete),
                        partial_ligand=int(len(ligand) != sizes[key]),
                        partial_pocket=int(any(p not in complete for p, _ in pocket.values())),
                    )
                    if not v["direct"] and (v["partial_site"] or v["partial_ligand"]):
                        v["direct"] = ""
                    v.update(
                        pdb=pdb,
                        chain=entry["chain"],
                        alternate=entry["alt"],
                        klifs_structure=entry["id"],
                        resolution=entry["resolution"],
                        coordinate_sha256=snapshot["coordinates"][name]["sha256"],
                    )
                    best[site, key] = (priority, v)
    location = {}
    for g, sites in genes.items():
        expected = {i for i, a in enumerate(snapshot["kinase_pockets"][g], 1) if a not in "_- "}
        complete = all(len(mapped[g][i]) == 1 for i in expected)
        for site, pos in sites.items():
            if len(votes[site]) == 1:
                location[site] = next(iter(votes[site]))
            elif not votes[site] and complete:
                location[site] = ("", "outside")
            else:
                location[site] = ("", "unknown")
    return best, location, reasons, audit


def run(root):
    snapshot, raw = inputs(root)
    canonical, _ = references.read(root)
    obs = observations(root)
    catalog_rows = verify_catalog(snapshot, obs)
    best, locations, reasons, audit = feature_map(snapshot, raw, canonical, obs)
    counts_by_split = defaultdict(Counter)
    with stage(root, "features", purpose="WT structural annotation of frozen menus") as (folder, _, counts):
        with table(folder / "features.csv", FIELDS) as out:
            for r in obs:
                idx, loc = locations[r["site"]]
                key = r["site"], r["ligand_key"]
                row = {
                    k: r[k]
                    for k in (
                        "site",
                        "partition",
                        "panel",
                        "compound",
                        "ligand_key",
                        "position",
                        "ref",
                        "alt",
                    )
                }
                row.update(
                    accession=canonical[r["gene"]]["accession"],
                    location=loc,
                    klifs_index=idx,
                    location_missing=int(loc == "unknown"),
                )
                if key in best:
                    v = best[key][1].copy()
                    expected = {
                        i for i, a in enumerate(snapshot["kinase_pockets"][r["gene"]], 1) if a not in "_- "
                    }
                    incomplete = v["partial_pocket"] or not expected.issubset(v["observed_positions"])
                    # The deposited coordinates define observed contacts. Distances to unobserved atoms are unknown.
                    v["weighted"] = "".join(map(str, v["weighted"]))
                    for col in ("contacts", "neighbors", "observed_positions"):
                        v[col] = "|".join(map(str, v[col]))
                    row.update(
                        v,
                        reason="observed",
                        contact_missing=int(v["direct"] == ""),
                        neighborhood_missing=int(incomplete or v["partial_site"]),
                        profile_missing=0,
                        partial_pocket=int(incomplete),
                    )
                else:
                    why = "|".join(sorted(reasons[key])) or "no_exact_kinase_ligand_candidate"
                    row.update(
                        reason=why,
                        contact_missing=1,
                        profile_missing=1,
                        neighborhood_missing=1,
                        partial_pocket="",
                    )
                counts_by_split[r["partition"]]["rows"] += 1
                counts_by_split[r["partition"]]["exact_complex"] += int(key in best)
                counts_by_split[r["partition"]]["direct_contact"] += int(row.get("direct", 0) or 0)
                counts_by_split[r["partition"]]["direct_unknown"] += row["contact_missing"]
                out.writerow(row)
        with table(folder / "candidate-audit.csv", AUDIT) as out:
            out.writerows(audit)
        counts.update(
            observations=len(obs),
            sites=len(locations),
            site_ligand_profiles=len(best),
            coordinate_files=len(snapshot["coordinates"]),
            klifs_entries=len(snapshot["records"]),
            catalog_structure_entries=catalog_rows,
        )
        summary = dict(
            counts=dict(counts),
            partitions=dict(counts_by_split),
            site_locations=dict(Counter(x[1] for x in locations.values())),
            candidate_dispositions=dict(Counter(r["outcome"] for r in audit)),
            genes_with_exact_complex=sorted({s.split(":")[0] for s, k in best}),
            features_sha256=digest(folder / "features.csv"),
            candidate_audit_sha256=digest(folder / "candidate-audit.csv"),
            snapshot_sha256=digest(SNAPSHOT),
        )
        save_json(folder / "summary.json", summary)
    return summary
