"""Regression checks for dose masking and native affinity eligibility."""

from unittest import TestCase

from kinase_study.affinity_extension import order, reagent_pairs, strength_interval
from kinase_study.harvard_dose import concordance, distinct


class ExternalTests(TestCase):
    def test_affinity_intervals_respect_units_censoring_and_touching_bounds(self):
        a = strength_interval("10000")
        self.assertEqual(a.low, 5)
        self.assertEqual(strength_interval("1").low, 9)
        self.assertEqual(order(a, strength_interval(">10000")), 1)
        self.assertIsNone(order(a, strength_interval(">=10000")))
        self.assertEqual(order(a, strength_interval("<10000")), -1)
        self.assertIsNone(order(strength_interval(">100"), strength_interval(">1000")))
        self.assertIsNone(order(a, strength_interval("")))
        self.assertIsNone(order(a, strength_interval("0")))
        self.assertEqual(order(a, strength_interval("1E4")), 0)

    def test_affinity_construct_pair_preserves_reagent_state(self):
        fields = dict(gene="ABL1", accession="NP_005148.2")
        rows = {
            "ABL1": fields | dict(mutant=False),
            "ABL1(E255K)-phosphorylated": fields | dict(mutant=True),
        }
        self.assertEqual(list(reagent_pairs(rows)), [])
        rows["ABL1-phosphorylated"] = fields | dict(mutant=False)
        self.assertEqual(
            list(reagent_pairs(rows)),
            [("ABL1(E255K)-phosphorylated", "ABL1-phosphorylated", "ABL1:E255K")],
        )

    def test_dose_roster_filters_ambiguous_cells_without_using_mutant_strength(self):
        def row(cid, parent, control, eligible):
            return dict(
                compound=cid, parent=parent, wt_native=str(control), full=cid, target_eligible=eligible
            )

        a, b, c, d = (
            row("A", "P", 10, True),
            row("B", "P", 20, True),
            row("C", "Q", 5, False),
            row("D", "R", 1, True),
        )
        menu, targets = distinct([a, b, c, d, d])
        self.assertEqual(list(menu), ["Q", "P"])
        self.assertEqual(targets, {"P": a})
        self.assertEqual(concordance([5, 5, 1], [8, 6, 7]), dict(pairs=3, credit=1.5, fraction=0.5))
