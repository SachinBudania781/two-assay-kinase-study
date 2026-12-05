from unittest import TestCase

from kinase_study.purchase_pipeline import (
    broker, checksum, fixture_rows, grading_input, prediction_input, run_worker, worker,
)


class PurchasePipelineTests(TestCase):
    def setUp(self):
        self.commitment = run_worker("select", {"fixture": True, "rows": fixture_rows()})
        self.sha = checksum(self.commitment)
        self.purchases = self.commitment["policies"]["mixed"]["sites"]["synthetic"]["purchases"]

    def test_broker_rejects_a_changed_commitment_and_extra_read_before_access(self):
        attempt = [*self.purchases, ["B", "synthetic", "V2"]]

        def read(_key):
            self.fail("An invalid request accessed the response store")

        with self.assertRaisesRegex(ValueError, "Requested cells"):
            broker(self.commitment, self.sha, "mixed", attempt, read)
        self.commitment["policies"]["mixed"]["budget"] = 3
        with self.assertRaisesRegex(ValueError, "Unrecognized"):
            broker(self.commitment, self.sha, "mixed", self.purchases, read)

    def test_known_answer_and_freeze_with_a_missing_read(self):
        expected = {"mixed": 15.0, "zero": 10.0}
        for policy, keys in (("mixed", self.purchases), ("zero", [])):
            seen = []

            def read(key):
                seen.append(list(key))
                return 10 if key[0] == "B" else None

            receipt = broker(self.commitment, self.sha, policy, keys, read)
            self.assertEqual(seen, keys)
            prediction = run_worker("predict", {policy: prediction_input(self.commitment, self.sha, receipt)})[policy]
            grader = grading_input(prediction, checksum(prediction), lambda key: 10 if key[2] == "V1" else int(key[2][1:]))
            self.assertEqual(run_worker("score", {policy: grader})[policy]["synthetic"], expected[policy])
            prediction["sites"]["synthetic"]["means"][0] = 100
            with self.assertRaisesRegex(ValueError, "changed"):
                run_worker("score", {policy: grader})

    def test_stdin_worker_runs_with_no_data_directory(self):
        result = worker("select", {"fixture": True, "rows": fixture_rows()})
        self.assertEqual(result, self.commitment)
