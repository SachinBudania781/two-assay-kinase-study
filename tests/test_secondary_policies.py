from types import SimpleNamespace
from unittest import TestCase

import numpy as np

from kinase_study.covariance import Prior, condition
from kinase_study.primary_policies import Action, update_action
from kinase_study.probe_search import TIE_CREDIT, score_queries
from kinase_study.secondary_policies import (
    allocate,
    batch,
    crossed_scenario,
    hidden_design,
    hidden_hash,
    mixed_search,
    select_mixed_arm,
)


def sample_case(gene="G", pos=1):
    rows = [
        dict(
            gene=gene,
            site=f"{gene}{pos}",
            position=pos,
            ref="A",
            alt="V",
            panel="A" if i < 2 else "B",
            compound=f"C{i}",
            ligand_key=f"L{i}-KEY",
        )
        for i in range(8)
    ]
    return SimpleNamespace(
        rows=rows,
        targets=list(range(2, 8)),
        menus={"A": [0, 1], "B": list(range(2, 8))},
        ids=[r["compound"] for r in rows],
        model=Prior(np.arange(8, dtype=float), np.eye(8), np.zeros(8)),
    )


class SecondaryTests(TestCase):
    def test_hash_example_input_order_and_alias_exclusion(self):
        self.assertEqual(
            hidden_hash("KIT", "D816V", "HMSL10001"),
            "665a6ab404e95fc411b271becc64692d6c7f0f29bc45f7d80dd2c65cbb722fea",
        )
        case = sample_case()
        t, _ = hidden_design(case)
        case.rows[0]["ligand_key"] = case.rows[t[0]]["ligand_key"].split("-")[0] + "-OTHER"
        case.rows[1]["compound"] = case.rows[t[1]]["compound"]
        _, menus = hidden_design(case)
        self.assertEqual(menus["A"], [])
        self.assertFalse(set(t).intersection(menus["B"]))
        case.targets.reverse()
        self.assertEqual(hidden_design(case)[0], t)

    def test_cartesian_includes_same_compound_id_in_distinct_screens(self):
        case = sample_case()
        case.ids[0] = case.ids[2]
        model = case.model
        target = [2, 3, 4]
        menus = {"A": [0, 1], "B": [2, 3, 4]}
        act, count, _ = mixed_search(model, target, menus, case.ids)
        self.assertEqual(count, 6)
        queries = np.array([(a, b) for a in menus["A"] for b in menus["B"]])
        _, brute = score_queries(model.mean, model.latent, target, queries)
        self.assertAlmostEqual(act.utility, max(brute))

    def test_mixed_gate_reuses_fallback_and_existing_transfer_wins_objective_tie(self):
        a, b, ab = (
            Action("A", (0, 1), 10.0),
            Action("B", (2, 3), 9.0),
            Action("AB", (1, 3), 10.0 + TIE_CREDIT / 2),
        )
        self.assertIs(select_mixed_arm(a, b, ab, {"K": 1.0}, {"K": 1.0}), a)
        self.assertIs(select_mixed_arm(a, b, ab, {"K": 0.0}, {"K": 1.0}), ab)
        self.assertIs(select_mixed_arm(a, b, ab, {"K": 0.0}, {"K": -1.0}), b)

    def test_each_missing_mixed_read_updates_only_on_the_other(self):
        c = sample_case()
        act = Action("AB", (0, 2), 0.0)
        for observed in act.cells:
            r = c.rows[observed]
            values = {(r["site"], r["panel"], r["compound"]): 7.0}
            found = update_action(c.model, c.rows, c.targets, act, values)
            want = condition(c.model, c.targets, [observed], [7.0])
            for a, b in zip(found, want):
                np.testing.assert_array_equal(a, b)

    def test_site_tie_numeric_position_diversity_and_two_by_two(self):
        cases = {
            s: sample_case(g, pos)
            for s, g, pos in [("x", "G", 10), ("y", "G", 2), ("z", "H", 2), ("w", "I", 2)]
        }
        b = {s: Action("B", (2, 3), 9.0) for s in cases}
        a = {s: Action("A", (0, 1), u) for s, u in [("x", 9.0), ("y", 8.0), ("z", 10.0), ("w", 11.0)]}
        priors = {s: 8.0 for s in cases}
        self.assertEqual(allocate(cases, b, priors), ["y", "x", "z"])
        self.assertEqual(allocate(cases, b, priors, unique_genes=True), ["y", "z", "w"])
        self.assertEqual(allocate({s: cases[s] for s in ("y", "z", "w")}, b, priors), [])
        responses = {
            (r["site"], r["panel"], r["compound"]): i for c in cases.values() for i, r in enumerate(c.rows)
        }
        crossed = batch(cases, {"optimized_b": b, "gated_a_or_b": a}, priors, responses)["crossed"]
        self.assertEqual(len(crossed), 4)
        self.assertEqual(crossed["optimized_b__gated_a_or_b"]["funded_sites"], ["y", "x", "z"])
        self.assertEqual(crossed["gated_a_or_b__optimized_b"]["funded_sites"], ["w", "z", "x"])
        self.assertEqual({r["readings"] for r in crossed.values()}, {6})
        first = crossed["optimized_b__optimized_b"]
        r = cases["y"].rows[2]
        responses[r["site"], r["panel"], r["compound"]] = 99
        changed = crossed_scenario(cases, b, priors, ["y", "x", "z"], responses)
        self.assertNotEqual(first["sites"]["y"]["display_order"], changed["sites"]["y"]["display_order"])
        for s in ("x", "z", "w"):
            self.assertEqual(first["sites"][s], changed["sites"][s])
        self.assertEqual(changed["sites"]["w"]["development_observed_gain"], 0.0)
