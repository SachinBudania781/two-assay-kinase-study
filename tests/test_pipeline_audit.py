from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from kinase_study.development import read_approved
from kinase_study.purchase_pipeline import worker


class DevelopmentAuditTests(TestCase):
    def test_archive_duplicates_and_unapproved_payloads(self):
        with TemporaryDirectory() as temp:
            path = Path(temp) / "responses.csv"
            data = (
                b"source,variant_cell,mutant_native,mutant_strength\n"
                b"source,B1,35,65\nsource,B1,35.0,65.00\n"
                b"source,B2,unapproved,unapproved\n"
            )
            path.write_bytes(data)
            self.assertEqual(read_approved(path, {("source", "B1")}, exact=True), {("source", "B1"): Decimal(65)})
            path.write_bytes(data + b"source,B1,36,64\n")
            with self.assertRaisesRegex(ValueError, "Conflicting duplicate"):
                read_approved(path, {("source", "B1")})

    def test_worker_denies_file_read_even_for_an_existing_path(self):
        with TemporaryDirectory() as temp:
            path = Path(temp) / "fixture.csv"
            path.write_bytes(b"test fixture")
            self.assertEqual(worker("isolation_check", {"responses": str(path)}), ["responses"])
