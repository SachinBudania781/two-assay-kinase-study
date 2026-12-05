"""Replay candidate discovery from the dated human KLIFS catalogs."""

from collections import defaultdict
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

from rdkit import Chem, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize

CATALOGS = Path(__file__).resolve().parents[1] / "inventory/klifs-catalogs.zip"


def location_templates(rows, canonical_pocket):
    def priority(r):
        mismatches = sum(a != b and a != "_" and b != "_" for a, b in zip(r["pocket"], canonical_pocket))
        return mismatches, r["missing_residues"], r["resolution"], r["pdb"], r["chain"], r["structure_ID"]

    selected = set()
    pdbs = set()
    for r in sorted(rows, key=priority):
        if r["pdb"] in pdbs:
            continue
        selected.add(r["structure_ID"])
        pdbs.add(r["pdb"])
        if len(selected) == 6:
            break
    return selected


def verify_catalog(snapshot, observations):
    catalogs = {}
    with ZipFile(CATALOGS) as archive:
        for name, source in snapshot["catalog_sources"].items():
            raw = archive.read(name + ".json")
            if hashlib.sha256(raw).hexdigest() != source["sha256"]:
                raise ValueError("Changed KLIFS catalog: " + name)
            catalogs[name] = json.loads(raw)
    wanted = defaultdict(set)
    for r in observations:
        wanted[r["gene"]].add(r["ligand_key"])
    kinase = {r["gene_name"]: r for r in catalogs["kinases"] if r["gene_name"] in wanted}
    roles = (("ligand_ID", "ligand"), ("allosteric_ligand_ID", "allosteric_ligand"))
    native_ids = {row[field] for gene in wanted for row in catalogs[gene] for field, _ in roles if row[field]}
    ligands = {}
    with rdBase.BlockLogs():
        for row in catalogs["ligands"]:
            if row["ligand_ID"] not in native_ids:
                continue
            mol = Chem.MolFromSmiles(row["SMILES"] or "")
            if mol is None or not mol.GetNumAtoms() or Chem.MolToInchiKey(mol) != row["InChIKey"]:
                continue
            ligands[row["ligand_ID"]] = (
                row["PDB-code"],
                Chem.MolToInchiKey(rdMolStandardize.FragmentParent(mol)),
            )
    found = {}
    for gene, keys in wanted.items():
        kin = kinase[gene]
        if snapshot["kinase_pockets"][gene] != kin["pocket"]:
            raise ValueError("Changed KLIFS reference")
        rows = [
            r
            for r in catalogs[gene]
            if r["species"] == "Human"
            and r["kinase_ID"] == kin["kinase_ID"]
            and r["resolution"]
            and r["resolution"] > 0
        ]
        templates = location_templates(rows, kin["pocket"])
        for row in rows:
            matches = []
            for field, code_field in roles:
                code, key = ligands.get(row[field], (None, None))
                if key in keys and code == row[code_field]:
                    matches.append(dict(key=key, code=code, role=field))
            idx = row["structure_ID"]
            if matches or idx in templates:
                found[idx] = dict(
                    gene=gene,
                    accession=kin["uniprot"],
                    pdb=row["pdb"],
                    chain=row["chain"],
                    alt=row["alt"],
                    resolution=row["resolution"],
                    id=idx,
                    matches=matches,
                    template=idx in templates,
                )
    recorded = {
        r["id"]: {k: v for k, v in r.items() if k not in {"mapping", "mapping_sha256"}}
        for r in snapshot["records"]
    }
    if found != recorded or len(recorded) != len(snapshot["records"]):
        raise ValueError("KLIFS candidate replay differs")
    return sum(len(catalogs[g]) for g in wanted)
