from math import asin, pi
from unittest import TestCase

from kinase_study.probe_search import order_credit
from kinase_study.verify_acquisition import boundary_checks, brute_force, reference_credit


class AcquisitionMathTests(TestCase):
    def test_arcsine_identity_including_limits(self):
        for r in (0.0, 1e-8, 0.1, 0.8, 0.99999, 1.0):
            self.assertAlmostEqual(float(order_credit(0.0, 1.0, r * r)), 0.5 + asin(r) / pi, places=12)

    def test_general_means_sign_and_units(self):
        for m, r in [(0.7, 0.45), (-2.0, 0.8), (-1e-6, 0.999)]:
            value = float(order_credit(m, 1.0, r * r))
            self.assertAlmostEqual(value, reference_credit(m, r, (1 - r * r) ** 0.5), places=12)
            self.assertAlmostEqual(value, float(order_credit(-5 * m, 25.0, r * r)), places=14)

    def test_zero_transfer_direct_and_singular_projections(self):
        self.assertEqual(boundary_checks()["zero_correlation_max_A_gain"], 0.0)

    def test_tiny_problem_exhaustive_including_off_shortlist_probes(self):
        checks = brute_force(draws=16_000)
        self.assertEqual([checks[p]["pairs"] for p in ("A", "B")], [6, 21])
