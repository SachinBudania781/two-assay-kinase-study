import csv
import tempfile
import unittest
from collections import Counter
from decimal import Decimal
from io import StringIO
from pathlib import Path

from kinase_study.fixture import replay
from kinase_study.fetch import download
from kinase_study.inventory import reconcile, wt_column
from kinase_study.storage import digest, number, pair_tables, read_rows, strength


class InventoryTests(unittest.TestCase):
    def test_download_verifies_fetched_and_cached_bytes(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            upstream = root / "source.txt"
            upstream.write_bytes(b"fixed source")
            item = "file", dict(url=upstream.as_uri(), bytes=upstream.stat().st_size, sha256=digest(upstream))
            self.assertEqual(download(root, item)["action"], "downloaded")
            self.assertEqual(download(root, item)["action"], "verified_cache")
            (root / "raw" / "file").write_bytes(b"unexpected")
            with self.assertRaises(ValueError):
                download(root, item)

    def test_precision_and_missingness(self):
        self.assertEqual(strength(99.95), Decimal("0.05"))
        self.assertEqual(strength(0), 100)
        self.assertEqual(strength(111), -11)
        self.assertEqual(strength(-1), 101)
        for invalid in (None, "", "<1", float("nan"), True):
            self.assertIsNone(number(invalid))

    def test_mask_and_pair_boundaries(self):
        def ingest(folder, value):
            masked, scoring = folder / "masked", folder / "scoring"
            masked.mkdir(parents=True)
            scoring.mkdir()
            wt = dict(batch="b", compound="c", gene="K", state="unspecified", label="K",
                      wt="K", mutation="", cell="D2", value=24.32)
            variant = wt | dict(label="K(A2G)", mutation="A2G", cell="D3", value=value)
            counts = Counter()
            with pair_tables(masked, scoring, counts) as out:
                out.flush("one", [wt, variant, variant | dict(batch="b2", cell="D4")])
                out.flush("two", [variant])
                out.flush("three", [wt, wt | dict(cell="D4"), variant])
            self.assertEqual(counts["matched_pairs"], 1)
            self.assertEqual(counts["excluded_missing_or_ambiguous_wt"], 3)
            self.assertEqual(counts["excluded_duplicate_native_match"], 2)
            self.assertEqual(list(read_rows(scoring / "responses.csv"))[0]["mutant_native"], str(value))
            return {f.name: f.read_bytes() for f in masked.iterdir()}

        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(ingest(Path(tmp) / "a", 99.99), ingest(Path(tmp) / "b", -4.32))

    def test_companion_orientation_dose_and_ambiguity(self):
        r = dict(source="book", batch="a", compound="HMSL1", wt_cell="D2", wt="ABL1-phosphorylated",
                 gene="ABL1", state="phosphorylated", wt_strength="10.05")
        sink = StringIO()
        writer = csv.DictWriter(sink, fieldnames=("source wt_cell batch compound wt companion_label "
                              "companion_cell native_strength companion_inhibition native_minus_companion status").split())
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "companion.csv"
            p.write_text("Compound,HMS LINCS ID,Dose,ABL1(p),WT\na,1,10uM,0,2\na,1,1uM,10,5\n")
            other = r | dict(wt="WT", gene="WT", state="unspecified")
            report = reconcile(p, [r, other, other | dict(batch="b", wt_cell="D4")], writer)
        self.assertEqual(report["statuses"], {"different": 1, "ambiguous_native_match": 2})
        self.assertEqual(Decimal(report["max_abs_difference"]), Decimal("0.05"))
        self.assertIsNone(wt_column(r, {"ABL1"}))

    def test_known_answer(self):
        self.assertEqual(replay("score"), {"prior": 14, "updated": 15})


if __name__ == "__main__":
    unittest.main()
