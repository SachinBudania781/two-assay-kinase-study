from unittest import TestCase
from unittest.mock import patch
import numpy as np
from kinase_study.covariance import Prior, condition
from kinase_study.primary_policies import Action, gate, primary, refit_gains


class PrimaryTests(TestCase):
    def test_gate_is_strict_and_returns_the_same_fallback_object(self):
        b = Action("B", (2, 3), 9.0)
        a = Action("A", (0, 1), 9.5)
        self.assertIs(gate(b, a, {"K1": 1.0})[0], b)
        a = Action("A", (0, 1), 9.51)
        for gap in (0.0, -1.0):
            self.assertIs(gate(b, a, {"K1": 1.0, "K2": gap})[0], b)
        self.assertIs(gate(b, a, {"K1": 1.0, "K2": 0.0001})[0], a)
        with self.assertRaises(ValueError):
            gate(b, a, {})

    def test_refits_receive_fixed_actions(self):
        model = Prior(np.zeros(4), np.eye(4), np.zeros(4))
        a = Action("A", (0, 1), 11.0)
        b = Action("B", (2, 3), 10.0)
        with patch("kinase_study.primary_policies.score_queries", return_value=(8.0, [10.0, 11.0])) as score:
            self.assertEqual(refit_gains([2, 3], {"K1": model, "K2": model}, b, a), {"K1": 1.0, "K2": 1.0})
        self.assertEqual(score.call_count, 2)
        for call in score.call_args_list:
            np.testing.assert_array_equal(call.args[-1], [[2, 3], [0, 1]])

    def test_zero_correlation_and_identical_fallback_posteriors(self):
        model = Prior(np.zeros(6), np.eye(6), np.zeros(6))
        _, b, chosen, _, _, _ = primary(
            model, {"K": model}, [2, 3, 4], {"A": [0, 1], "B": [2, 3, 4, 5]}, list("ABCDEF")
        )
        self.assertIs(b, chosen)
        out = condition(model, [2, 3, 4], b.cells, [1.0, 2.0])
        same = condition(model, [2, 3, 4], chosen.cells, [1.0, 2.0])
        for x, y in zip(out, same):
            np.testing.assert_array_equal(x, y)
