from unittest import TestCase
import numpy as np

from kinase_study.covariance import Prior, condition, display_order, kernels, prior


def row(panel, compound, weighted=""):
    return dict(
        site="S",
        panel=panel,
        compound=compound,
        weighted=weighted,
        rank=0.5,
        scale=10 if panel == "A" else 20,
        parent_smiles="CCO",
    )


class CovarianceTests(TestCase):
    def test_missing_contact_has_orthogonal_direction(self):
        rows = [row("A", "1"), row("B", "2"), row("A", "3", "2" + "0" * 84), row("B", "4", "1" + "0" * 84)]
        chem, rank, contact = kernels(rows)
        np.testing.assert_allclose(chem, np.ones((4, 4)))
        np.testing.assert_allclose(rank, chem)
        expected = np.eye(4)
        expected[2, 3] = expected[3, 2] = 1
        np.testing.assert_allclose(contact, expected)
        rows[1]["rank"] = 0.7
        self.assertAlmostEqual(kernels(rows)[1][0, 1], np.exp(-0.5))

    def test_native_units_and_variance_allocation(self):
        rows = [row("A", "1"), row("B", "2")]
        sd = {"A": 0.05, "B": 0.3}
        primary = prior(rows, [15, 30], sd, 0.5, 0.3)
        np.testing.assert_allclose(primary.noise, [0.3, 10.8])
        self.assertAlmostEqual(primary.latent[0, 1], (2 / 3) * 0.5 * 0.7 * 1 * 6)
        self.assertAlmostEqual(
            prior(rows, [15, 30], sd, 0.5, 0.3, drop_contact=True).latent[0, 1], 0.5 * 0.7 * 6
        )
        self.assertEqual(prior(rows, [15, 30], sd, 0.0, 0.3).latent[0, 1], 0.0)

    def test_two_readings_against_scalar_solution(self):
        model = Prior(
            np.array([10.0, 20.0, 30.0]),
            np.array([[4.0, 1.0, 2.0], [1.0, 5.0, 1.0], [2.0, 1.0, 4.0]]),
            np.array([1.0, 2.0, 1.0]),
        )
        # Inverse of [[5,1],[1,7]] is [[7,-1],[-1,5]] / 34.
        mean, cv = condition(model, [2, 0, 1], [0, 1], [12.0, 16.0])
        self.assertAlmostEqual(mean[0], 30 + (13 * 2 + 3 * (-4)) / 34)
        self.assertAlmostEqual(cv[0, 0], 5 - (13 * 2 + 3) / 34)
        np.testing.assert_allclose(mean[1:], [12, 16])
        np.testing.assert_allclose(cv[1:, :], 0, atol=1e-12)

    def test_repeats_and_missing_readings(self):
        model = Prior(np.array([10.0, 20.0]), np.array([[3.0, 1.0], [1.0, 3.0]]), np.array([1.0, 1.0]))
        mean, cv = condition(model, [0], [0, 1], [14.0, None], independent_repeat=True)
        np.testing.assert_allclose(mean, [13])
        np.testing.assert_allclose(cv, [[1.75]])
        mixed, mc = condition(model, [0], [0, 0], [14.0, 13.0], independent_repeat=[False, True])
        np.testing.assert_allclose(mixed, [14])
        np.testing.assert_allclose(mc, [[0]], atol=1e-12)
        m, var = condition(model, [0, 1], [0, 1], [np.nan, None])
        np.testing.assert_allclose(m, model.mean)
        np.testing.assert_allclose(var, [[4, 1], [1, 4]])
        with self.assertRaises(ValueError):
            condition(model, [0], [0, 0], [12.0, 12.0])

    def test_singular_consistency_and_lexical_display_tie(self):
        model = Prior(np.zeros(2), np.ones((2, 2)), np.zeros(2))
        m, cv = condition(model, [0, 1], [0, 1], [5, 5])
        np.testing.assert_allclose(m, [5, 5])
        np.testing.assert_allclose(cv, 0.0, atol=1e-12)
        with self.assertRaisesRegex(ValueError, "inconsistent"):
            condition(model, [0], [0, 1], [4, 5])
        self.assertEqual(display_order([6, 6, 7], ["b", "a", "z"]), [2, 1, 0])
