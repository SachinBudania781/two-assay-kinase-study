from decimal import Decimal
from types import SimpleNamespace
from unittest import TestCase

import numpy as np

from kinase_study.controls import b_leaders, diverse_pair, public_example
from kinase_study.covariance import prior
from kinase_study.informer import activity, fit_binary_profiles, posterior_activity, site_profiles


class ControlTests(TestCase):
    def test_b_leaders_use_the_six_targets_and_preserve_stable_ties(self):
        case = SimpleNamespace(
            targets=list(range(6)),
            ids=list("BACDEFG"),
            model=SimpleNamespace(mean=np.array([3.0, 3.0, 2.0, 1.0, 0.0, 0.0, 100.0])),
        )
        self.assertEqual(b_leaders(case), (1, 0))

    def test_diverse_pair_maximizes_fingerprint_distance(self):
        matrix = np.array([[1.0, 0.3, 0.1], [0.3, 1.0, 0.1], [0.1, 0.1, 1.0]])
        self.assertEqual(diverse_pair([0, 1, 2], list("BAC"), matrix), (1, 2))

    def test_binary_cutoff_and_missing_purchases(self):
        self.assertEqual(activity(Decimal("65")), 1)
        self.assertEqual(activity(Decimal("64.9999")), 0)
        self.assertIsNone(activity(None))
        matrix = fit_binary_profiles([[1, np.nan], [0, 1]])
        self.assertNotEqual(matrix[0, 1], 0.0)
        expected = posterior_activity(matrix, [1], [0, 1], [1])
        np.testing.assert_allclose(posterior_activity(matrix, [0, 1], [0, 1], [None, 1]), expected)
        self.assertEqual(expected[1], 1.0)

    def test_informer_fit_excludes_every_site_of_the_held_out_gene(self):
        def case(g, s):
            return SimpleNamespace(
                rows=[dict(gene=g, site=s, panel="B", compound="c")], ids=["c"], menus={"B": [0]}
            )

        cases = {"a": case("G", "a"), "b": case("G", "b"), "c": case("H", "c")}
        learned = site_profiles(cases, "G", ["c"], {("c", "B", "c"): 50})
        np.testing.assert_allclose(learned, np.array([[2 / 9]]))

    def test_rank_only_keeps_marginal_scales_and_cross_screen_factor(self):
        rows = [dict(panel="A", scale=10), dict(panel="B", scale=20)]
        rank = np.array([[1.0, 0.8], [0.8, 1.0]])
        m = prior(
            rows, [1, 2], {"A": 1, "B": 0.5}, 0.75, 0.1, branches=(np.eye(2), rank, np.eye(2)), rank_only=True
        )
        np.testing.assert_allclose(m.noise, [10.0, 10.0])
        np.testing.assert_allclose(m.latent, [[90.0, 54.0], [54.0, 90.0]])

    def test_pinned_public_pkis1_example(self):
        result = public_example()
        self.assertEqual(result["candidate_pairs"], 15)
        self.assertEqual(result["selected_pair"], ["44386338", "9827373"])
        self.assertTrue(result["posterior_matches_reference"])
