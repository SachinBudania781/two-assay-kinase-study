from decimal import Decimal
from unittest import TestCase

import numpy as np

from kinase_study.baseline import CONTINUOUS, fit
from kinase_study.locked_analysis import paired_site, panel_inference, batch_gain
from kinase_study.locked_choices import isolated
from kinase_study.purchase_pipeline import checksum


class RegistrationTests(TestCase):
    def test_missing_tie_bounds_and_cluster_estimates(self):
        truth = [Decimal(1), Decimal(1), Decimal(3), None]
        a = [1, 2, 3, 4]
        result = paired_site(a, a, truth)
        self.assertEqual(
            (result["lower"], result["upper"], result["missing_pairs"]), (0, 0, 3)
        )
        self.assertEqual(paired_site(a, a, truth[:-1] + [Decimal(4)])["gated"], 5.5)
        rows = [dict(site=s, gene=s, menu=[s], **result) for s in "ABC"]
        self.assertEqual(panel_inference(rows)["descriptive_interval"], [0, 0])
        sites = [dict(site=g, gene=g, position=1, variant="A1V") for g in "ABC"]
        gains = dict(A=1, B=2, C=3)
        self.assertIsNone(
            batch_gain(sites, ["A", "A", "C"], gains, gains, one_per_gene=True)
        )
        self.assertEqual(
            batch_gain(sites, ["A", "A", "C"], gains, gains)["gain_per_bundle"], 5 / 3
        )

    def test_complete_masked_selector_on_four_invented_sites(self):
        sites = {}
        for gene in "WXYZ":
            rr = []
            for i in range(12):
                r = {k: 0.0 for k in CONTINUOUS}
                r.update(
                    site=gene + "1",
                    gene=gene,
                    ref="A",
                    alt="V",
                    position="1",
                    partition="development",
                    rank=(i % 6) / 6,
                    wt=float(i),
                    scale=10.0,
                    direct=None,
                    location="unknown",
                    compound=f"C{i}",
                    panel="A" if i < 4 else "B",
                    source=gene,
                    variant_cell=f"V{i}",
                    ligand_key=f"P{i}-ID",
                )
                rr.append(r)
            eye = np.eye(12).tolist()
            sites[gene + "1"] = dict(
                rows=rr,
                targets=list(range(4, 10)),
                catalog=list(range(6, 12)),
                branches=[eye] * 3,
                shuffled_contact=eye,
                scaffold_model="mock",
            )
        one = fit(rr, np.zeros(len(rr)))
        base = dict(means={"A": one, "B": one}, residual_sd={"A": 1.0, "B": 1.0})
        m = dict(base, rho=0.0, eta=0.1, outer_fold_models={"D": base})
        inputs = dict(
            sites=sites,
            primary=m,
            disjoint=m,
            scaffold_models={"mock": m},
            binary_compounds=[f"C{i}" for i in range(4, 12)],
            binary_profiles=[[0.5] * 8],
        )
        output = isolated(inputs)
        self.assertEqual(output["pre_reveal"]["g"], 0)
        self.assertEqual(output["pre_reveal"]["model_free_primary_ceiling"], 0)
        self.assertEqual(output["input_sha256"], checksum(inputs))
        for key, plans in output["policies"].items():
            self.assertEqual(checksum(plans), output["hashes"][key]["actions_sha256"])
            if key.startswith("batch/"):
                self.assertEqual(sum(len(v["purchases"]) for v in plans.values()), 6)
        self.assertEqual(output["policies"]["uniform/B"]["W1"]["denominator"], 28)
