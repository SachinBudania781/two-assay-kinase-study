from types import SimpleNamespace
from unittest import TestCase
from unittest.mock import patch
from pathlib import Path

import numpy as np

from kinase_study.features import feature_map
from kinase_study.model_data import midranks
from kinase_study.structure_input import Ineligible, chosen_atoms, profile, reference_map


def point(x):
    return np.array([[float(x), 0, 0]])


class StructuralTests(TestCase):
    def test_exact_cutoffs_and_weighted_contact(self):
        observed = {1: point(0), 2: point(6), 3: point(6.01), 4: point(8.01)}
        pocket = {i: (i, "I.1") for i in observed}
        result = profile(1, observed, pocket, point(4))
        self.assertEqual((result["direct"], result["neighbors"], result["contacts"]), (1, [1, 2], [1, 2, 3]))
        self.assertEqual(result["weighted"], [2, 2, 1] + [0] * 82)

    def test_alternate_conformers_and_hydrogens(self):
        def atom(label, occ=1, hydrogen=False):
            return SimpleNamespace(altloc=label, occ=occ, element=SimpleNamespace(is_hydrogen=hydrogen))

        common, a, b = atom("\0"), atom("A", 0.7), atom("B", 0.3)
        atoms = [common, a, b, atom("A", 0), atom("B", 1, True)]
        self.assertEqual(chosen_atoms(atoms, ""), [common, a])
        self.assertEqual(chosen_atoms(atoms, "B"), [common, b])

    def test_canonical_alignment_and_construct_exclusions(self):
        contents = {
            "_struct_ref.": [dict(id="1", db_name="UNP", pdbx_db_accession="P0", entity_id="2")],
            "_struct_ref_seq.": [
                dict(
                    ref_id="1",
                    pdbx_strand_id="A",
                    align_id="1",
                    seq_align_beg="1",
                    seq_align_end="3",
                    db_align_beg="1",
                    db_align_end="3",
                )
            ],
            "_entity.": [dict(id="2", pdbx_mutation=None)],
            "_entity_poly.": [dict(entity_id="2", pdbx_seq_one_letter_code_can="ACG")],
            "_struct_ref_seq_dif.": [],
        }
        with patch("kinase_study.structure_input.rows", side_effect=lambda block, key: contents[key]):
            entry = dict(chain="A", accession="P0")
            self.assertEqual(reference_map(None, entry, "DACG")[1], {1: 2, 2: 3, 3: 4})
            with self.assertRaisesRegex(Ineligible, "sequence_not_exact_wt"):
                reference_map(None, entry, "DAAG")
            contents["_entity."][0]["pdbx_mutation"] = "C2V"
            with self.assertRaisesRegex(Ineligible, "deposited_mutant_construct"):
                reference_map(None, entry, "DACG")

    def test_best_valid_structure_and_partial_residue(self):
        entries = []
        for i, (pdb, chain, resolution) in enumerate(
            [("0002", "A", 1.5), ("0001", "B", 1.5), ("0001", "A", 1.5), ("0003", "A", 1.0)]
        ):
            entries.append(
                dict(
                    gene="G",
                    accession="P",
                    id=i,
                    chain=chain,
                    pdb=pdb,
                    alt="",
                    resolution=resolution,
                    matches=[dict(key="lig", code="LG")],
                )
            )
        snap = dict(
            records=entries,
            kinase_pockets={"G": "A" + "_" * 84},
            coordinates={r["pdb"] + ".gz": dict(sha256="digest") for r in entries},
        )
        obs = [dict(site="G:C1V", gene="G", position=1, ligand_key="lig", parent_smiles="C")]

        def prepare(block, model, entry, canonical):
            if entry["pdb"] == "0003":
                raise Ineligible("deposited_mutant_construct")
            return {1: point(0)}, {1: (1, "I.1")}, {"LG": [point(10)]}, set()

        with (
            patch("kinase_study.features.gemmi.cif.read"),
            patch("kinase_study.features.gemmi.make_structure_from_block"),
            patch("kinase_study.features.prepare", side_effect=prepare),
        ):
            best, location, _, audit = feature_map(
                snap, Path("."), {"G": dict(sequence="C", accession="P")}, obs
            )
        row = best["G:C1V", "lig"][1]
        self.assertEqual((row["pdb"], row["chain"], row["partial_site"], row["direct"]), ("0001", "A", 1, ""))
        self.assertEqual(location["G:C1V"], (1, "I"))
        self.assertEqual(sum(r["outcome"] == "qualifies" for r in audit), 3)

    def test_wt_rank_ties(self):
        np.testing.assert_allclose(midranks([0, 0, 100]), [0.25, 0.25, 1])
        np.testing.assert_allclose(midranks([7]), [0.5])
