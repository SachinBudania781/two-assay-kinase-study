from decimal import Decimal
from unittest import TestCase

import numpy as np

from kinase_study.calibrate import GRID, choose, evaluate, hidden_pairs, pair_losses, quartile_queries
from kinase_study.model_data import observation_key


class CalibrationTests(TestCase):
    def test_quartiles_use_stable_ids_and_distinct_eligible_cells(self):
        rows = [
            dict(panel="B", rank=rank, compound=code)
            for rank, code in [(0, "A"), (0.5, "B"), (0, "C"), (1.0, "Z"), (1.0, "Y"), (0.5, "D")]
        ]
        rows.append(dict(panel="A", rank=0.25, compound="AA"))
        self.assertEqual(quartile_queries(rows, "B"), (0, 1))
        tied = [dict(panel="B", rank=0.5, compound=code) for code in ["B", "A"]]
        self.assertEqual(quartile_queries(tied, "B"), (1, 0))

    def test_only_pairs_with_neither_member_purchased_count(self):
        self.assertEqual(hidden_pairs([2, 5, 7, 8], (0, 5)), [(0, 2), (0, 3), (2, 3)])
        self.assertEqual(hidden_pairs([2, 5, 7, 8], (2, 7)), [(1, 3)])

    def test_probabilities_and_native_ties(self):
        truth = [Decimal("10"), Decimal("10.0000000000000001"), Decimal("10.0")]
        losses = pair_losses(np.array([1.0, 2.0, 1.0]), np.zeros((3, 3)), truth, [(0, 1), (0, 2), (1, 2)])
        self.assertEqual(losses, [(0.0, False), (0.0, True), (0.0, False)])
        losses = pair_losses(np.zeros(2), np.eye(2), truth[:2], [(0, 1)])
        self.assertEqual(losses, [(0.25, False)])

    def test_grid_and_tie_breaker(self):
        self.assertEqual(len(set(GRID)), 12)
        rows = [
            dict(rho=0.5, eta=0.1, brier=0.1),
            dict(rho=0.25, eta=0.3, brier=0.1 + 1e-13),
            dict(rho=0.25, eta=0.6, brier=0.1 + 1e-13),
            dict(rho=0, eta=0.6, brier=0.1 + 2e-12),
        ]
        self.assertEqual((choose(rows)["rho"], choose(rows)["eta"]), (0.25, 0.6))

    def test_outer_mean_and_inner_residual_scale_ignore_held_gene(self):
        rows = []
        strengths = {}
        genes = {"G1", "G2", "G3"}
        for gene in sorted(genes | {"TEST"}):
            for panel, width in (("A", 4), ("B", 6)):
                for i in range(width):
                    r = dict(
                        site=gene,
                        gene=gene,
                        panel=panel,
                        compound=str(i),
                        wt=10 * i,
                        rank=i / (width - 1),
                        scale=10,
                        delta_charge=0,
                        delta_volume=0,
                        delta_hydropathy=0,
                        direct=None,
                        location="unknown",
                        shortlisted="1",
                        weighted="",
                        parent_smiles="CCO",
                        partition="test" if gene == "TEST" else "development",
                    )
                    rows.append(r)
                    if gene != "TEST":
                        strengths[observation_key(r)] = r["wt"] + (i % 3) * int(gene[1:])
        summary, model, _, actions = evaluate(rows, strengths, genes)
        changed = {key: (value + 100 if key[0] == "G1" else value) for key, value in strengths.items()}
        _, shifted, _, shifted_actions = evaluate(rows, changed, genes)
        self.assertEqual(model["outer_fold_models"]["G1"], shifted["outer_fold_models"]["G1"])
        self.assertNotEqual(model["outer_fold_models"]["G2"], shifted["outer_fold_models"]["G2"])
        self.assertEqual(actions, shifted_actions)
        self.assertEqual(
            (summary["sites"], summary["validation_actions"], summary["test_responses_decoded"]), (3, 6, 0)
        )
