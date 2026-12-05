"""Regression checks for the post-registration purchase and grade boundaries."""

from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase
from unittest.mock import patch

import numpy as np

from kinase_study.covariance import Prior
from kinase_study.test_grade import reconcile
from kinase_study.test_reveal import release, uniform_predictions


class TestExecutionTests(TestCase):
    def test_vault_skips_unapproved_payloads_and_accounts_for_unavailable_cells(self):
        with TemporaryDirectory() as directory:
            root = Path(directory)
            pointer = root / "masked" / "harvard"
            pointer.mkdir(parents=True)
            (pointer / "CURRENT").write_text("v1", encoding="ascii")
            vault = root / "scoring" / "harvard" / "v1"
            vault.mkdir(parents=True)
            (vault / "responses.csv").write_bytes(
                b"source,variant_cell,mutant_native,mutant_strength\n"
                b"workbook,Data!C2,49.80,50.20\n"
                b"workbook,Data!C3,this payload is skipped\n"
                b"workbook,Data!C4,,\n"
            )
            ok, unapproved, blank, absent = [("B", "workbook", f"Data!C{i}") for i in range(2, 6)]
            allowed = {ok, blank, absent}
            self.assertEqual(
                release(root, allowed, allowed), {ok: "50.20", blank: None, absent: None}
            )
            with self.assertRaisesRegex(ValueError, "outside"):
                release(root, {unapproved}, allowed)

    def test_uniform_pair_conditions_only_on_its_own_two_values(self):
        rows = [
            dict(panel="B", source="fixture", variant_cell=f"D{i}", compound=f"C{i}")
            for i in range(4)
        ]
        job = dict(
            site="site",
            screen="B",
            spec=dict(rows=rows, targets=[0, 1, 2, 3]),
            fit={},
            receipts=[dict(cell=["B", "fixture", f"D{i}"], strength=str(i + 10)) for i in range(4)],
        )
        model = Prior(np.arange(4, dtype=float), np.eye(4), np.ones(4))
        with patch("kinase_study.test_reveal.make_case", return_value=SimpleNamespace(model=model)):
            first = uniform_predictions(job)["records"]
            job["receipts"][0]["strength"] = "99"
            amended = uniform_predictions(job)["records"]
        self.assertTrue(all(x != y for x, y in zip(first[:3], amended[:3])))
        self.assertEqual(first[3:], amended[3:])

    def test_rank_reconciliation_keeps_native_ties_and_missing_pair_counts(self):
        ids = list("abcd")
        means = [10, 10, 5, 0]
        groups = [["a", "b"], ["c"], ["d"]]
        observed = [Decimal(v) for v in ("25.00", "25.0", "24.5", "10")]
        self.assertEqual(reconcile(means, groups, ids, observed, observed), (5.5, 5.5, 0))
        self.assertEqual(reconcile(means, groups, ids, observed, observed, band=1), (4.5, 4.5, 0))
        missing = observed[:3] + [None]
        self.assertEqual(reconcile(means, groups, ids, missing, missing), (None, 2.5, 3))
        with self.assertRaisesRegex(ValueError, "disagree"):
            reconcile(means, groups[::-1], ids, observed, observed)
