"""Inspect reference-aligned WT chains and calculate observed heavy-atom contacts."""

from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
from pathlib import Path

import gemmi
import numpy as np

from .fetch import download

SNAPSHOT = Path(__file__).resolve().parents[1] / "inventory/klifs-snapshot.json.gz"


def inputs(root):
    snapshot = json.loads(gzip.decompress(SNAPSHOT.read_bytes()))
    cache = root / "structural-inputs"
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(lambda item: download(cache, item), snapshot["coordinates"].items()))
    return snapshot, cache / "raw"


def rows(block, table):
    cols = block.get_mmcif_category(table)
    return [dict(zip(cols, values)) for values in zip(*cols.values())]


class Ineligible(ValueError):
    """A deposited structure cannot verify the required WT complex."""


def reference_map(block, entry, canonical):
    chain, accession = entry["chain"], entry["accession"]
    refs = {
        r["id"]: r
        for r in rows(block, "_struct_ref.")
        if r["db_name"] == "UNP" and r["pdbx_db_accession"] == accession
    }
    spans = [
        r for r in rows(block, "_struct_ref_seq.") if r["ref_id"] in refs and r["pdbx_strand_id"] == chain
    ]
    entities = {refs[r["ref_id"]]["entity_id"] for r in spans}
    if len(entities) != 1:
        raise Ineligible("chain_accession_unresolved")
    entity = entities.pop()
    declaration = next(r for r in rows(block, "_entity.") if r["id"] == entity).get("pdbx_mutation")
    if declaration and str(declaration).strip().lower() not in {
        "no",
        "none",
        "wild-type",
        "wild type",
        "wt",
        "n/a",
    }:
        raise Ineligible("deposited_mutant_construct")
    poly = next(r for r in rows(block, "_entity_poly.") if r["entity_id"] == entity)
    seq = "".join(poly["pdbx_seq_one_letter_code_can"].split())
    map_ = {}
    align_ids = {r["align_id"] for r in spans}
    for dif in rows(block, "_struct_ref_seq_dif."):
        reason = str(dif.get("details") or "").lower()
        if dif["align_id"] in align_ids and (
            any(t in reason for t in ("mutation", "variant", "deletion", "substitution"))
        ):
            raise Ineligible("annotated_sequence_difference")
    for span in spans:
        try:
            lo, hi, db_lo, db_hi = (
                int(span[k]) for k in ("seq_align_beg", "seq_align_end", "db_align_beg", "db_align_end")
            )
        except (TypeError, ValueError):
            raise Ineligible("unresolved_sequence_alignment")
        frag = seq[lo - 1 : hi]
        if not frag or hi - lo != db_hi - db_lo:
            raise Ineligible("nonlinear_sequence_alignment")
        if canonical[db_lo - 1 : db_hi] != frag:
            # Resolve an isoform offset only if the complete deposited segment is a unique exact match.
            if canonical.count(frag) != 1:
                raise Ineligible("sequence_not_exact_wt")
            db_lo = canonical.index(frag) + 1
        for i in range(lo, hi + 1):
            pos = db_lo + i - lo
            if i in map_ and map_[i] != pos:
                raise Ineligible("ambiguous_alignment")
            map_[i] = pos
    return entity, map_


SIDECHAINS = dict(
    A="CB",
    R="CB CG CD NE CZ NH1 NH2",
    N="CB CG OD1 ND2",
    D="CB CG OD1 OD2",
    C="CB SG",
    Q="CB CG CD OE1 NE2",
    E="CB CG CD OE1 OE2",
    G="",
    H="CB CG ND1 CD2 CE1 NE2",
    I="CB CG1 CG2 CD1",
    L="CB CG CD1 CD2",
    K="CB CG CD CE NZ",
    M="CB CG SD CE",
    F="CB CG CD1 CD2 CE1 CE2 CZ",
    P="CB CG CD",
    S="CB OG",
    T="CB OG1 CG2",
    W="CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2",
    Y="CB CG CD1 CD2 CE1 CE2 CZ OH",
    V="CB CG1 CG2",
)


def chosen_atoms(residue, alt):
    atoms = [a for a in residue if not a.element.is_hydrogen and a.occ > 0]
    codes = defaultdict(float)
    for a in atoms:
        if a.altloc != "\0":
            codes[a.altloc] += a.occ
    if not alt and codes:
        alt = min(codes, key=lambda key: (-codes[key], key))
    return [a for a in atoms if a.altloc in ("\0", alt)]


def near(first, second, radius):
    if not len(first) or not len(second):
        return False
    return bool(np.any(np.sum((first[:, None, :] - second[None, :, :]) ** 2, axis=2) <= radius**2))


def prepare(block, model, entry, canonical):
    entity, numbering = reference_map(block, entry, canonical)
    observed = {}
    labels = {}
    complete = set()
    ligands = defaultdict(list)
    for chain in model:
        if chain.name != entry["chain"]:
            continue
        for res in chain:
            atoms = chosen_atoms(res, entry["alt"])
            coords = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in atoms]).reshape(-1, 3)
            if not len(coords):
                continue
            if res.entity_id == entity and res.label_seq in numbering:
                pos = numbering[res.label_seq]
                if gemmi.find_tabulated_residue(res.name).one_letter_code.upper() != canonical[pos - 1]:
                    raise Ineligible("observed_residue_mismatch")
                if pos in observed:
                    raise Ineligible("ambiguous_residue")
                observed[pos] = coords
                required = set(("N CA C O " + SIDECHAINS[canonical[pos - 1]]).split())
                if required.issubset(a.name.strip() for a in atoms):
                    complete.add(pos)
                labels[str(res.seqid).strip()] = pos
            elif res.label_seq is None:
                ligands[res.name].append(coords)
    pocket = {}
    for idx, pdb_pos, region in entry["mapping"]:
        pos = labels.get(str(pdb_pos).strip())
        if pos is not None:
            if idx in pocket or pos in {v[0] for v in pocket.values()}:
                raise Ineligible("ambiguous_pocket_mapping")
            pocket[idx] = (pos, region)
    if not pocket:
        raise Ineligible("no_mapped_pocket")
    return observed, pocket, ligands, complete


def profile(site, observed, pocket, ligand):
    edited = observed[site]
    contacts = []
    neighbors = []
    for idx, (pos, _) in sorted(pocket.items()):
        cloud = observed[pos]
        if near(edited, cloud, 6):
            neighbors.append(idx)
        if near(ligand, cloud, 4):
            contacts.append(idx)
    return dict(
        direct=int(near(ligand, edited, 4)),
        contacts=contacts,
        neighbors=neighbors,
        observed_positions=sorted(pocket),
        weighted=[(2 if i in neighbors else 1) if i in contacts else 0 for i in range(1, 86)],
    )
