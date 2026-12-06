"""Regression and artifact checks for the exploratory analysis."""

import json
import unittest
from collections import Counter

import numpy as np

from kinase_study.purchase_pipeline import checksum
from kinase_study.test_reveal import load_gzip

from .encode import FOLDER, window
from .plan import donors
from .projection import feature_kernel, fit_head, inputs


class Numerics(unittest.TestCase):
    def test_coordinates_at_edges_and_middle(self):
        for n, pos in ((19, 1), (700, 1), (700, 255), (700, 509), (700, 700)):
            wt, mt, i, start = window("A" * n, f"A{pos}D")
            self.assertEqual(i + start + 1, pos)
            self.assertEqual(len(wt), min(n, 511))
            self.assertEqual([j for j in range(len(wt)) if wt[j] != mt[j]], [i])
            self.assertEqual(mt[i], "D")
        for invalid in ("D5A", "A0D", "A12D", "A2A"):
            with self.assertRaises(ValueError):
                window("A" * 10, invalid)

    def test_kernel_is_normalized_psd_including_zero_rows(self):
        ligand = np.array([[0.0, 0], [1.0, 2], [2.0, -3], [2.0, -3]])
        pocket = np.ones_like(ligand)
        k = feature_kernel(ligand, pocket, dict(u=np.eye(2), v=np.eye(2)))
        np.testing.assert_array_equal(np.diag(k), np.ones(4))
        self.assertAlmostEqual(k[2, 3], 1.0)
        self.assertEqual(k[0, 1], 0.0)
        self.assertGreaterEqual(np.linalg.eigvalsh(k).min(), -1e-12)

    def test_exclusions_apply_before_fitting(self):
        records = [
            dict(
                gene=g,
                site=g + ":A1V",
                smiles=s,
                scaffold=f,
                ligand_key=s,
                weighted="",
                response=float(i) + j,
            )
            for i, g in enumerate(("K1", "K2", "K3"))
            for j, (s, f) in enumerate((("CC", "hold"), ("CCC", "keep"), ("CCCC", "keep")))
        ]
        emb = {r["site"]: np.random.default_rng(i).normal(size=320) for i, r in enumerate(records)}
        h = fit_head(records, emb, "K1", ["hold"])
        for r in records:
            if r["gene"] == "K1" or r["scaffold"] == "hold":
                r["response"] += 10000
        self.assertEqual(h, fit_head(records, emb, "K1", ["hold"]))
        self.assertEqual((h["train_rows"], h["genes"]), (4, ["K2", "K3"]))
        self.assertEqual(h["parameters"], 4 * (33 + 111))
        _, absent = inputs("CC", np.ones(320), "")
        _, observed = inputs("CC", np.ones(320), "0" * 85)
        self.assertEqual((absent[-2], observed[-2]), (1, 0))


class Artifacts(unittest.TestCase):
    def test_fits_and_kinase_permutation(self):
        heads = load_gzip(FOLDER / "projections.json.gz")
        enc = load_gzip(FOLDER / "embeddings.json.gz")["sites"]
        audit = json.loads((FOLDER / "fit-audit.json").read_text())
        self.assertEqual(checksum(heads), audit["audit"]["projection_sha256"])
        self.assertEqual(Counter(v["partition"] for v in enc.values()), {"test": 11, "development": 23})
        for stage in heads.values():
            for head in stage.values():
                self.assertNotIn(head["excluded_gene"], head["genes"])
                self.assertTrue(all(enc[s]["partition"] == "development" for s in head["site_counts"]))
        mapping = donors([s for s, v in enc.items() if v["partition"] == "test"])
        self.assertEqual(mapping, audit["permutation"])
        self.assertEqual(set(mapping), set(mapping.values()))
        for a, b in mapping.items():
            self.assertEqual(a.split(":")[0], b.split(":")[0])
        self.assertEqual(sum(a != b for a, b in mapping.items()), 10)

    def test_replay_and_comparability(self):
        data = json.loads((FOLDER / "results.json").read_text())
        self.assertEqual(data["native_targets_verified"], 66)
        full = data["registered_references"]["main"]["own_b"]
        replay = data["replay"]["registered_replay"]
        self.assertEqual(full["total_credit"], replay["total_credit"])
        self.assertAlmostEqual(full["hidden_brier"]["mean"], replay["hidden_brier"]["mean"])
        for name, r in data["replay"].items():
            self.assertEqual(len(r["per_site_credit"]), 11)
            self.assertTrue(all(0 <= x <= 15 for x in r["per_site_credit"].values()))
            self.assertEqual(sum(b["n"] for b in r["credit_by_number_bought"]), 165)
            self.assertEqual(
                sum(b["n"] for b in r["hidden_pairs_by_targets_with_contact"].values()),
                r["hidden_brier"]["n"],
            )
            if name.endswith("/fixed_optimized_b"):
                self.assertEqual(r["purchases"], replay["purchases"])
            if name.endswith("/best_a") or name.endswith("/fixed_best_a"):
                self.assertEqual(r["hidden_brier"]["n"], 165)
