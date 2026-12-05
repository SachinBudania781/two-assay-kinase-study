from collections import Counter
from itertools import product
from unittest import TestCase

import numpy as np

from kinase_study.precision import compositions, grouped_intervals, pair_credit


class PrecisionTests(TestCase):
    def test_multinomial_compositions_match_literal_site_weighted_resampling(self):
        sizes = np.array([1, 2, 3])
        sites = np.array([[2, 4, 5, -1, 1, 6], [-2, 2, 0, 3, 3, 0]], dtype=float)
        gene = np.repeat(np.arange(3), sizes)
        sums = np.column_stack([sites[:, gene == g].sum(axis=1) for g in range(3)])
        patterns, weights = compositions(3)
        draws = np.random.default_rng(39).integers(0, 3, size=(125, 3))
        counted = Counter(tuple(np.bincount(q, minlength=3)) for q in draws)
        frequencies = np.array([[counted[tuple(p)] for p in patterns]] * len(sites))
        result = grouped_intervals(sums, sizes, patterns, frequencies)
        literal = np.array([
            np.concatenate([sites[:, gene == g] for g in draw], axis=1).mean(axis=1)
            for draw in draws
        ])
        np.testing.assert_allclose(result, np.quantile(literal, [0.025, 0.975], axis=0))
        exhaustive = Counter(tuple(np.bincount(draw, minlength=3)) for draw in product(range(3), repeat=3))
        np.testing.assert_allclose(weights, [exhaustive[tuple(p)] / 27 for p in patterns])

    def test_credit_has_half_ties_and_bounds(self):
        truth = np.array([[0, 0, 2, 3, 4, 5]])
        self.assertEqual(pair_credit(truth, truth), 14.5)
        self.assertEqual(pair_credit(-truth, truth), 0.5)
        self.assertEqual(pair_credit(truth, truth + np.array([0, 0, 0, 1, 1, 1])), 14.5)
        self.assertEqual(pair_credit(np.zeros_like(truth), truth), 7.5)
