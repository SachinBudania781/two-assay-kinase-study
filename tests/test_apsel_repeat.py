from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

import numpy as np

from kinase_study import apsel_repeat as replay
from kinase_study.apsel_source import SOURCE, identify, split_table, store


def example(mutant):
    lines = []
    for k, drug in enumerate(replay.load(replay.CHEM)):
        lines += [
            f"{drug} 10 ABL1 {k} {k + 1} {k}",
            f"{drug} 10 ABL1 E255K {mutant} 15 14",
            f"{drug} 100 KIT {k} {k} {k}",
            f"{drug} 10 KIT T670I 3 {mutant} 4",
        ]
        if k < 5:
            lines += [f"{drug} 10 RET {k} 0 1", f"{drug} 10 RET Y791F 1 3 2"]
    return split_table([(31, "\n".join(lines))])


class ApselTests(TestCase):
    def test_mask_and_choices_unchanged_after_mutant_perturbation(self):
        mask, reads = example(99)
        changed_mask, changed_reads = example(-14)
        self.assertNotEqual(reads, changed_reads)
        self.assertEqual(mask, changed_mask)
        with TemporaryDirectory() as d:
            path = Path(d) / "mask.json"
            store(path, dict(source_sha256=SOURCE, rows=mask))
            first, _ = replay.build(path)
            store(path, dict(source_sha256=SOURCE, rows=changed_mask))
            second, _ = replay.build(path)
        self.assertEqual(first, second)
        self.assertEqual(set(first["actions"]), {"ABL1:E255K", "KIT:T670I"})
        self.assertEqual(first["coverage"]["KIT:T670I"]["status"], "different_wt_atp")
        self.assertEqual(first["coverage"]["RET:Y791F"]["wt_matched"], 5)
        self.assertEqual(
            first["actions"]["ABL1:E255K"]["targets"], list(reversed(sorted(replay.load(replay.CHEM))))[:6]
        )

    def test_predict_reads_only_the_committed_pair_and_preserves_repeat_noise(self):
        mask, reads = example(13)
        with TemporaryDirectory() as d:
            path = Path(d) / "mask.json"
            store(path, dict(source_sha256=SOURCE, rows=mask))
            plan, models = replay.build(path)
            for col in (1, 2):
                allowed = {a["menu"][k]["mutant_row"] for a in plan["actions"].values() for k in a["probes"]}
                restricted = {cell: reads[col - 1][cell] for cell in allowed}
                with (
                    patch.object(replay, "checked_plan", return_value=(plan, models)),
                    patch.object(replay, "column_values", return_value=restricted),
                ):
                    predictions = replay.predictions(Path(d), col)["sites"]
                for site, (prior, t, q) in models.items():
                    a = plan["actions"][site]
                    y = replay.values_for(a, a["probes"], restricted)
                    obs = prior.latent + np.diag(prior.noise)
                    update = np.linalg.solve(obs[np.ix_(q, q)], y - prior.mean[q])
                    expected = prior.mean[t] + prior.latent[np.ix_(t, q)] @ update
                    np.testing.assert_allclose(predictions[site]["two_probe"], expected)

    def test_sources_retain_domain_and_reject_duplicate_rows(self):
        self.assertEqual(identify("JAK2 JH1 JH2 V617F"), ("JAK2 JH1 JH2", "V617F"))
        self.assertEqual(identify("EGFR (ErbB1)"), ("EGFR", None))
        with self.assertRaisesRegex(ValueError, "Duplicate reagent"):
            split_table([(31, "PP121 10 ABL1 1 3 2\nPP121 10 ABL1 1 3 2")])
        with TemporaryDirectory() as d:
            store(Path(d) / "read-1.json", dict(source_sha256=SOURCE, column=1, values={}))
            with self.assertRaisesRegex(ValueError, "differs"):
                replay.column_values(Path(d), 1)
