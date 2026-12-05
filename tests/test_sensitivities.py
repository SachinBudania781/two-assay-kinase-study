"""Check contact matching and the fixed-budget replay on small known-answer cases."""

from unittest import TestCase

from kinase_study.contact_mechanism import contact_category, match_pairs
from kinase_study.cost_replay import verify_cost


class SensitivityTests(TestCase):
    def test_missing_annotations_stay_separate_from_contact_discordance(self):
        self.assertEqual(contact_category([1, None], [1, 0]), "contact_supported")
        self.assertEqual(contact_category([1, 0], [0, 0]), "contact_discordant")
        self.assertEqual(contact_category([0, None], [0, 0]), "source_contact_missing")
        self.assertEqual(contact_category([1, 1], [None, 0]), "target_contact_missing")
        self.assertEqual(contact_category([1, 0], [1, 1]), "both_targets_contact")

    def test_matching_maximizes_pairs_before_minimizing_distance(self):
        def candidates(rows):
            return [dict(pair=k, geometry=(v, z)) for k, v, z in rows]

        supported = candidates([((0, 1), 0.10, 0.25), ((0, 2), 0, 0.25)])
        discordant = candidates([((1, 2), 0.09, 0.25), ((1, 3), 0.19, 0.25), ((2, 3), 0.10, 0.40)])
        self.assertEqual(match_pairs(supported, discordant), [((0, 1), (1, 3)), ((0, 2), (1, 2))])

    def test_setup_reuse_reprices_bundles_without_unlocking_extra_cells(self):
        scenarios = {"X:1": (4, ["P", "Q"]), "X:2": (2, ["P", "Q"]), "X:3": (1, ["P", "R"])}
        data = {}
        main = {}
        for position, (site, (gain, ids)) in enumerate(scenarios.items(), 1):
            coords = [["B", name, str(position)] for name in ids]
            data[site] = dict(
                rows=[
                    dict(
                        panel=p,
                        source=c,
                        variant_cell=a,
                        compound=c,
                        gene="X",
                        position=position,
                        alt="V",
                    )
                    for p, c, a in coords
                ]
            )
            main[site] = dict(purchases=coords, expected_credit=8 + gain)
        name = "cost/optimized_b/A1.0/setup0.5"
        locked = dict(
            pre_reveal=dict(sites={s: {"U0": 8} for s in main}),
            policies={"main/optimized_b": main, name: main | {"X:3": {"purchases": []}}},
            cost_ledger={
                name: [
                    dict(site="X:1", charged=3, remaining=3),
                    dict(site="X:2", charged=2, remaining=1),
                ]
            },
        )
        _, ledger, remaining, paid = verify_cost(locked, {"sites": data}, "optimized_b", 1.0, 0.5)
        self.assertEqual(remaining, 1)
        self.assertEqual(len(paid), 2)
        self.assertEqual(ledger[1]["newly_set_up"], [])
        self.assertEqual(ledger[1]["reused_setup"], [("B", "P"), ("B", "Q")])
        self.assertEqual(sum(len(entry["paid_cells"]) for entry in ledger), 4)
        locked["cost_ledger"][name][1]["charged"] = 3
        with self.assertRaisesRegex(ValueError, "charge"):
            verify_cost(locked, {"sites": data}, "optimized_b", 1.0, 0.5)
