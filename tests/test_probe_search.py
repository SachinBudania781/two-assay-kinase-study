from unittest import TestCase

import numpy as np

from kinase_study.probe_search import (
    TIE_CREDIT,
    explained_fractions,
    lexical_maximum,
    order_credit,
    search_screen,
)


class SearchTests(TestCase):
    def test_global_maximum_breaks_ties_without_chaining(self):
        scores = np.array([10.0, 10.0 + 0.8 * TIE_CREDIT, 10.0 + 1.6 * TIE_CREDIT])
        self.assertEqual(lexical_maximum(scores), (1, 2))

    def test_menu_ids_determine_lexical_order_and_all_pairs(self):
        ids = ["Z", "A", "K", "target1", "target2"]
        result = search_screen(np.zeros(5), np.eye(5), ids, [3, 4], [2, 0, 1])
        self.assertEqual([[ids[i] for i in q] for q in result.queries], [["A", "K"], ["A", "Z"], ["K", "Z"]])
        self.assertEqual((result.winner, result.tie_count), (0, 3))
        np.testing.assert_array_equal(result.utilities, 0.5)

    def test_singular_and_zero_variance_queries(self):
        for sign in (1.0, -1.0):
            vectors = np.array([[1.0, 0.0], [sign, 0.0], [1.0, 1.0], [0.0, 0.0]])
            cov = vectors @ vectors.T
            _, _, v, f = explained_fractions(cov, [2, 3], np.array([[0, 1], [0, 3]]))
            np.testing.assert_allclose(f, 0.5, atol=1e-15)
            np.testing.assert_equal(v, [2.0])
        cov = np.zeros((4, 4))
        for means, expected in (([0.0, 0.0, 0.0, 0.0], 0.5), ([0.0, 0.0, 0.0, 1.0], 1.0)):
            self.assertEqual(search_screen(means, cov, list("abcd"), [2, 3], [0, 1]).utilities[0], expected)

    def test_nearly_redundant_queries_against_independent_dense_solve(self):
        corr = 1 - 2.0**-19
        matrix = np.eye(4)
        matrix[0, 1] = matrix[1, 0] = corr
        matrix[0, 2] = matrix[2, 0] = 0.5
        matrix[1, 2] = matrix[2, 1] = 0.5001
        _, _, v, f = explained_fractions(matrix, [2, 3], np.array([[0, 1]]))
        c = matrix[2, :2] - matrix[3, :2]
        self.assertAlmostEqual(f.item(), float(c @ np.linalg.solve(matrix[:2, :2], c) / v.item()), places=11)

    def test_full_credit_for_direct_reading_at_different_native_scales(self):
        cov = np.diag([1e-8, 1e8, 9.0])
        _, _, _, f = explained_fractions(cov, [0, 1], np.array([[1, 0]]))
        self.assertEqual(f.item(), 1.0)
        self.assertEqual(float(order_credit(0.0, 1.0, f.item())), 1.0)

    def test_rejects_invalid_geometry_or_roster(self):
        cov = np.eye(4)
        cov[0, 1] = cov[1, 0] = 1.0
        cov[1, 2] = cov[2, 1] = 0.3
        with self.assertRaisesRegex(ValueError, "singular query support"):
            search_screen(np.zeros(4), cov, list("abxy"), [2, 3], [0, 1])
        for q in ([-1, 0], [0, 0], [1, 4]):
            with self.assertRaises(ValueError):
                search_screen(np.zeros(4), np.eye(4), list("abcd"), [2, 3], q)
        with self.assertRaises(ValueError):
            order_credit(0.0, 1.0, 1.1)
