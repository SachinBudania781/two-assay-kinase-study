from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

import numpy as np

from kinase_study.baseline import fit, predict, site_weights, train_screen
from kinase_study.development import approved_coordinates, read_approved
from kinase_study.model_data import observation_key


def row(site, compound, wt=0):
    return dict(
        site=site,
        compound=compound,
        wt=wt,
        rank=0.5,
        delta_charge=0,
        delta_volume=0,
        delta_hydropathy=None,
        direct=None,
        location="unknown",
        gene=site,
        panel="B",
        partition="development",
        scale=10,
    )


class BaselineTests(TestCase):
    def test_other_substitution_at_test_residue_blocks_shared_cell(self):
        dev = row("A", "1") | dict(position=1, source="book", variant_cell="A1")
        test = row("B", "2") | dict(position=3, source="book", variant_cell="B3", partition="test")
        tables = {
            "reagents.csv": [dict(id="other", gene="B", position="3")],
            "evidence.csv": [dict(id="other", panel="B", source="book", variant_cell="A1")],
        }
        with (
            patch("kinase_study.development.current", return_value=Path(".")),
            patch("kinase_study.development.read_rows", side_effect=lambda p: tables[p.name]),
        ):
            with self.assertRaisesRegex(ValueError, "test-residue"):
                approved_coordinates(None, [dev, test])

    def test_weighted_ridge_matches_closed_form(self):
        rows = [row("A", "1", -1), row("B", "2", 1), row("B", "3", 1)]
        y = np.array([1, 5, 5])
        params = fit(rows, y)
        np.testing.assert_allclose(site_weights(rows), [0.5, 0.25, 0.25])
        self.assertAlmostEqual(params["coef"][0], 3)
        self.assertAlmostEqual(params["coef"][1], 2 / 1.1)
        self.assertAlmostEqual(predict([row("C", "4", 0) | dict(location="new category")], params)[0], 3)

    def test_test_rows_cannot_enter_fit(self):
        with self.assertRaisesRegex(ValueError, "development"):
            fit([row("A", "1") | dict(partition="test")], [0])

    def test_held_out_residuals_native_units_and_floor(self):
        rr = [row("A", "1"), row("B", "2")]
        _, metrics = train_screen(rr, {observation_key(r): float(i * 2) for i, r in enumerate(rr)})
        self.assertEqual(metrics["held_out_genes"], 2)
        self.assertAlmostEqual(metrics["ridge_rmse_native"], 20)
        self.assertAlmostEqual(metrics["residual_sd_normalized"], 2)
        _, flat = train_screen(rr, {observation_key(r): 1.0 for r in rr})
        self.assertEqual(flat["residual_sd_normalized"], 0.1)

    def test_vault_allowlist_skips_payload_completely(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "responses.csv"
            body = (
                b"source,variant_cell,mutant_native,mutant_strength\nbook,X,\xff\x00,garbage\nbook,Y,21,79\n"
            )
            path.write_bytes(body)
            self.assertEqual(read_approved(path, {("book", "Y")}), {("book", "Y"): 79})
            path.write_bytes(body + b"book,Y,21,79\n")
            self.assertEqual(read_approved(path, {("book", "Y")}), {("book", "Y"): 79})
            path.write_bytes(body + b"book,Y,22,78\n")
            with self.assertRaisesRegex(ValueError, "Conflicting duplicate"):
                read_approved(path, {("book", "Y")})
