import unittest
from decimal import Decimal

from rdkit import Chem
from kinase_study.chemistry import (
    block_index,
    drawing_consistent,
    identifiers,
    identity_row,
    overlaps,
    rank_key,
)
from kinase_study.verification_parser import numeric_dose
from kinase_study.verify import agree


class CohortTests(unittest.TestCase):
    def test_salts_and_stereoisomers_share_exclusion_parent(self):
        a = identifiers(Chem.MolFromSmiles("C[C@H](Cl)C(=O)O"))
        b = identifiers(Chem.MolFromSmiles("C[C@@H](Cl)C(=O)[O-].[Na+]"))
        self.assertNotEqual(a[0], b[0])
        self.assertEqual(a[1], b[1])
        index = block_index([dict(compound="a", possible_keys={a[0]}, possible_parents={a[1]})])
        self.assertEqual(overlaps(index, dict(compound="b", full=b[0], parent=b[1])), {"a"})

    def test_both_identities_of_a_conflict_are_blocked(self):
        key = Chem.MolToInchiKey(Chem.MolFromSmiles("CCCN"))
        r = identity_row("A", "A1", "", 1, "drug", "CCCC", key)
        self.assertEqual(r["status"], "supplied_key_conflict")
        index = block_index([r])
        for full in (r["full"], key):
            self.assertEqual(overlaps(index, dict(compound="B1", full=full, parent=full[:14])), {"A1"})

    def test_unspecified_drawing_and_contradictory_stereo(self):
        supplied = Chem.MolFromSmiles("C[C@H](O)Cl")
        self.assertTrue(drawing_consistent(supplied, Chem.MolFromSmiles("CC(O)Cl")))
        self.assertFalse(drawing_consistent(supplied, Chem.MolFromSmiles("C[C@@H](O)Cl")))

    def test_order_uses_numeric_native_wt_then_key_then_id(self):
        rows = [
            dict(wt_native=v, full=k, compound=c)
            for v, k, c in [
                ("10", "a", "2"),
                ("2.0", "c", "1"),
                ("2", "b", "2"),
                ("2.00", "b", "1"),
                ("-1", "z", "1"),
            ]
        ]
        self.assertEqual(
            [(Decimal(r["wt_native"]), r["full"], r["compound"]) for r in sorted(rows, key=rank_key)],
            [(-1, "z", "1"), (2, "b", "1"), (2, "b", "2"), (2, "c", "1"), (10, "a", "2")],
        )

    def test_audit_detects_changed_order_or_missing_native_row(self):
        with self.assertRaises(ValueError):
            agree("shortlist", {("site", 1): ["A", "B"]}, {("site", 1): ["B", "A"]})
        with self.assertRaises(ValueError):
            agree("row", {"a": 0}, {})
        self.assertTrue(numeric_dose({"unit": "µM", "dose": "1.0"}))
        self.assertTrue(numeric_dose({"unit": "nM", "dose": "1000"}))
        self.assertFalse(numeric_dose({"unit": "µM", "dose": ""}))
