from decimal import Decimal
from unittest import TestCase

from kinase_study.audit_development import audit, copy_screen
from kinase_study.model_data import observation_key


def fixture():
    src = {"a": {"sha256": "aaaa"}, "b": {"sha256": "bbbb"}, "alias": {"sha256": "aaaa"}}
    dev = dict(
        panel="A",
        source="a",
        variant_cell="C1",
        wt_cell="D1",
        source_sha256="aaaa",
        batch="x",
        partition="development",
        gene="G",
        accession="P1",
        position="1",
        alt="Y",
        ref="A",
        state="WT",
        reagent="dev",
        compound="C",
        site="G:A1Y",
        full="KEY",
        scope="measured",
        purchase="eligible",
        dose_nm="1000",
    )
    test = dev | dict(
        panel="B",
        source="b",
        source_sha256="bbbb",
        variant_cell="C2",
        gene="H",
        accession="P2",
        position="9",
        reagent="test",
        site="H:A9Y",
        partition="test",
    )
    reagents = [
        dict(
            id=r["reagent"],
            position=r["position"],
            canonical_accession=r["accession"],
            status="resolved",
            ref=r["ref"],
            alt=r["alt"],
            state=r["state"],
        )
        for r in (dev, test)
    ]
    reagents.append(reagents[1] | dict(id="other", alt="E"))
    shared = dict(
        screen_id="screen",
        variant_plate="",
        variant_well="",
        variant_protein_batch="",
        tracer_id="",
        experimental_run_id="",
        stock_id="",
    )
    evidence = [
        {k: r[k] for k in ("panel", "source", "variant_cell", "wt_cell", "compound", "batch", "dose_nm")}
        | shared
        | {"id": r["reagent"]}
        for r in (dev, test)
    ]
    evidence.append(evidence[1] | dict(id="other", variant_cell="C3"))
    return [dev, test], reagents, evidence, src


class AuditTests(TestCase):
    def test_run_location_shared_with_an_alternate_held_out_reagent(self):
        rows, reagents, evidence, src = fixture()
        for e in (evidence[0], evidence[-1]):
            e.update(experimental_run_id="run", variant_plate="plate", variant_well="A10")
        with self.assertRaisesRegex(ValueError, "share an explicit run"):
            audit(rows, rows, reagents, evidence, src)

    def test_substitution_identity_must_match_even_at_same_residue(self):
        rows, reagents, evidence, src = fixture()
        reagents[0]["alt"] = "G"
        with self.assertRaisesRegex(ValueError, "provenance disagrees"):
            audit(rows, rows, reagents, evidence, src)

    def test_audit_excludes_all_alternates_at_test_residues(self):
        rows, reagents, evidence, src = fixture()
        summary, lineage, _ = audit(rows, rows, reagents, evidence, src)
        self.assertEqual(summary["test_residue_reagents_excluded"], 2)
        self.assertEqual(summary["alternate_test_reagents_excluded"], 1)
        self.assertEqual(summary["test_residue_native_cells_excluded"], 2)
        self.assertEqual(len(lineage), 1)

    def test_an_alias_with_same_source_bytes_and_cell_is_blocked(self):
        rows, reagents, evidence, src = fixture()
        evidence[-1].update(source="alias", variant_cell="C1")
        with self.assertRaisesRegex(ValueError, "copied source-cell"):
            audit(rows, rows, reagents, evidence, src)

    def test_a_different_compound_id_cannot_duplicate_selected_chemical_identity(self):
        rows, reagents, evidence, src = fixture()
        rows.append(rows[0] | dict(variant_cell="C9", compound="C-alias"))
        with self.assertRaisesRegex(ValueError, "chemical identity"):
            audit(rows, rows, reagents, evidence, src)

    def test_exact_cross_panel_matches_flag_complete_copied_profiles(self):
        rows, _, _, _ = fixture()
        a = rows[0] | dict(wt_native="12.34", ligand_key="PARENT1")
        b = a | dict(panel="B", source="b", source_sha256="bbbb")
        c = a | dict(compound="D", ligand_key="PARENT2")
        d = b | dict(compound="D", ligand_key="PARENT2")
        labels = {observation_key(r): Decimal("15") for r in (a, b, c, d)}
        audit = copy_screen([a, b, c, d], [a, b, c, d], labels)
        self.assertEqual(audit["sites_with_all_shared_records_identical_and_at_least_two_matches"], 1)
        self.assertEqual(audit["shared_pinned_source_files"], 0)
        labels[observation_key(d)] = Decimal("15.0000000000000001")
        self.assertEqual(
            copy_screen([a, b, c, d], [a, b, c, d], labels)["exact_wt_and_development_response_matches"], 1
        )
