"""Audit native lineage and recalibrate on development genes absent from the test set."""

from collections import Counter, defaultdict
from decimal import Decimal
import json

from .baseline import model_rows
from .calibrate import MIN_GENES, evaluate, save_calibration
from .development import approved_coordinates, development_strengths
from .model_data import frozen, observation_key
from .storage import LOCK, current, digest, read_rows, save_json, stage, table


def native_key(r):
    return r["panel"], r["source"], r["variant_cell"]


def residue(r):
    return r["canonical_accession"], r["position"]


def repeated_groups(keys):
    return sum(count > 1 for count in Counter(keys).values())


def run_location(row):
    key = tuple(row[k] for k in ("experimental_run_id", "variant_plate", "variant_well"))
    return key if all(key) else None


def audit(rows, manifest, reagents, evidence, source_pins):
    manifest = [r for r in manifest if r["scope"] == "measured"]
    eligible = [r for r in manifest if r["purchase"] == "eligible"]
    dev = [r for r in eligible if r["partition"] == "development"]
    test = [r for r in eligible if r["partition"] == "test"]
    test_residues = {(r["accession"], r["position"]) for r in test}
    training = {native_key(r) for r in rows if r["partition"] == "development"}
    if training != {native_key(r) for r in dev} or len(training) != len(dev):
        raise ValueError("Training rows do not match unique frozen development cells")
    if any((r["accession"], r["position"]) in test_residues for r in dev):
        raise ValueError("A training row shares a held-out accession and residue")
    if any(source_pins[r["source"]]["sha256"] != r["source_sha256"] for r in manifest):
        raise ValueError("Frozen row does not match its pinned source digest")

    by_id = {r["id"]: r for r in reagents}
    by_cell = defaultdict(list)
    all_repeats = []
    withheld = {r["id"] for r in reagents if residue(r) in test_residues}
    denied_addresses = set()
    withheld_locations = set()
    for e in evidence:
        by_cell[native_key(e)].append(e)
        r = by_id[e["id"]]
        if e["id"] in withheld:
            denied_addresses.add((source_pins[e["source"]]["sha256"], e["variant_cell"]))
            if location := run_location(e):
                withheld_locations.add(location)
        if r["status"] == "resolved":
            all_repeats.append(
                (*residue(r), r["ref"], r["alt"], r["state"], e["dose_nm"], e["panel"], e["compound"])
            )
    addresses = [(r["source_sha256"], r["variant_cell"]) for r in dev]
    if set(addresses) & denied_addresses or len(set(addresses)) != len(dev):
        raise ValueError("A copied source-cell address overlaps training or a test-residue reagent")

    repeated_eligible = repeated_groups(
        (r["panel"], r["accession"], r["position"], r["alt"], r["state"], r["dose_nm"], r["full"])
        for r in dev
    )
    if repeated_eligible:
        raise ValueError(
            "Multiple eligible development cells share the same screen, substitution and chemical identity"
        )

    lineage = []
    for r in dev:
        candidates = by_cell[native_key(r)]
        if len(candidates) != 1:
            raise ValueError("Training cell has ambiguous provenance")
        e = candidates[0]
        stated, mapped = by_id[e["id"]], (r["accession"], r["position"])
        if (
            e["id"] != r["reagent"]
            or stated["status"] != "resolved"
            or residue(stated) != mapped
            or any(stated[k] != r[k] for k in ("ref", "alt", "state"))
            or any(r[k] != e[k] for k in ("compound", "wt_cell", "batch", "dose_nm"))
        ):
            raise ValueError("Training provenance disagrees with frozen roster")
        lineage.append(
            {
                k: r[k]
                for k in ("site", "compound", "full", "panel", "source", "variant_cell", "source_sha256")
            }
            | {
                k: e[k]
                for k in (
                    "screen_id",
                    "experimental_run_id",
                    "variant_plate",
                    "variant_well",
                    "variant_protein_batch",
                    "tracer_id",
                    "stock_id",
                )
            }
        )

    physical_keys = [key for r in lineage if (key := run_location(r))]
    if withheld_locations.intersection(physical_keys):
        raise ValueError("Training and held-out reagents share an explicit run, plate and well")
    if repeated_groups(physical_keys):
        raise ValueError("An explicit run, plate and well appears more than once in the training data")
    evidence_fields = (
        "experimental_run_id",
        "variant_plate",
        "variant_well",
        "variant_protein_batch",
        "tracer_id",
        "stock_id",
    )
    populated = {
        p: {field: sum(bool(r[field]) for r in lineage if r["panel"] == p) for field in evidence_fields}
        for p in ("A", "B")
    }
    shared = {r["gene"] for r in dev} & {r["gene"] for r in test}
    retained = {r["gene"] for r in dev} - shared
    detail = dict(
        development_cells=len(dev),
        test_cells=len(test),
        shared_genes=sorted(shared),
        gene_disjoint_development_genes=sorted(retained),
        test_residues=len(test_residues),
        test_residue_reagents_excluded=len(withheld),
        alternate_test_reagents_excluded=len(withheld - {r["reagent"] for r in test}),
        test_residue_native_cells_excluded=len(denied_addresses),
        cross_partition_native_cell_collisions=0,
        duplicate_eligible_within_screen_identity_groups=0,
        repeated_candidate_groups_in_native_evidence=repeated_groups(all_repeats),
        explicit_run_plate_well_cells_checked=len(physical_keys),
        repeated_explicit_run_plate_well_groups=0,
        populated_lineage_fields_by_panel=populated,
    )
    return detail, lineage, dev


def copy_screen(dev, rows, strengths):
    """Compare only development records at common exact parent identities and the same substitution."""
    parents = {observation_key(r): r["ligand_key"] for r in rows}
    matched = defaultdict(lambda: defaultdict(list))
    for r in dev:
        key = (r["site"], r["state"], r["dose_nm"], parents[observation_key(r)])
        matched[key][r["panel"]].append(r)
    counts = Counter()
    copied_profiles = defaultdict(list)
    for (site, *_), panels in matched.items():
        if set(panels) != {"A", "B"}:
            continue
        if len(panels["A"]) != 1 or len(panels["B"]) != 1:
            counts["ambiguous_cross_panel_parent_groups"] += 1
            continue
        a, b = panels["A"][0], panels["B"][0]
        wt_match = Decimal(a["wt_native"]) == Decimal(b["wt_native"])
        response_match = strengths[observation_key(a)] == strengths[observation_key(b)]
        counts["exact_parent_matches"] += 1
        counts["exact_wt_and_development_response_matches"] += int(wt_match and response_match)
        counts["shared_pinned_source_files"] += int(a["source_sha256"] == b["source_sha256"])
        copied_profiles[site].append(wt_match and response_match)
    counts["sites_with_all_shared_records_identical_and_at_least_two_matches"] = sum(
        len(flags) >= 2 and all(flags) for flags in copied_profiles.values()
    )
    return {
        k: counts[k]
        for k in (
            "exact_parent_matches",
            "ambiguous_cross_panel_parent_groups",
            "exact_wt_and_development_response_matches",
            "shared_pinned_source_files",
            "sites_with_all_shared_records_identical_and_at_least_two_matches",
        )
    }


def checked_primary(root, active_genes, feature_sha):
    folder = current(root, "calibrate")
    summary = json.loads((folder / "summary.json").read_text())
    if summary["genes"] != sorted(active_genes) or summary["features_sha256"] != feature_sha:
        raise ValueError("Calibration inputs changed")
    for name, value in summary["outputs_sha256"].items():
        if digest(folder / name) != value:
            raise ValueError("Calibration artifact changed: " + name)
    model = json.loads((folder / "model.json").read_text())
    folds = model["outer_fold_models"]
    if (
        set(folds) != active_genes
        or any(
            set(fit["genes"]) != active_genes - {held}
            for held, fold in folds.items()
            for fit in fold["means"].values()
        )
        or any(set(fit["genes"]) != active_genes for fit in model["means"].values())
    ):
        raise ValueError("Calibration training ancestry does not match the development split")
    return summary, digest(folder / "model.json")


def run(root):
    rows = model_rows(root)
    verified = frozen(root)
    reagent_folder = current(root, "reagents")
    reagents = list(read_rows(reagent_folder / "reagents.csv"))
    evidence = list(read_rows(reagent_folder / "evidence.csv"))
    detail, lineage, dev = audit(rows, read_rows(verified / "manifest.csv"), reagents, evidence, LOCK)
    approved = approved_coordinates(root, rows)
    if approved.keys() != {native_key(r) for r in dev}:
        raise ValueError("Development response access differs from audited training scope")
    feature_sha = digest(current(root, "features") / "features.csv")
    primary, model_sha = checked_primary(root, {r["gene"] for r in dev}, feature_sha)
    retained = set(detail["gene_disjoint_development_genes"])
    with stage(
        root, "audit_development", purpose="audit training lineage and recalibrate without test genes"
    ) as (folder, _, counts):
        strengths = development_strengths(root, rows, exact=True)
        detail["cross_panel_copy_screening"] = copy_screen(dev, rows, strengths)
        eligible = sorted({r["source"] for r in dev})
        detail["source_files_by_panel"] = {
            p: len({r["source"] for r in dev if r["panel"] == p}) for p in ("A", "B")
        }
        for name in eligible:
            if digest(root / "raw" / name) != LOCK[name]["sha256"]:
                raise ValueError("A training source archive was changed: " + name)
        if detail["cross_panel_copy_screening"][
            "sites_with_all_shared_records_identical_and_at_least_two_matches"
        ]:
            raise ValueError("A cross-panel development profile needs source-copy investigation")
        with table(
            folder / "development-lineage.csv",
            "site compound full panel source variant_cell source_sha256 screen_id experimental_run_id variant_plate "
            "variant_well variant_protein_batch tracer_id stock_id",
        ) as out:
            out.writerows(lineage)
        sensitivity = {"status": "insufficient_kinase_groups", "genes": sorted(retained)}
        if len(retained) >= MIN_GENES:
            subset = folder / "gene-disjoint"
            subset.mkdir()
            evaluation = evaluate(rows, strengths, retained)
            evaluation[0]["features_sha256"] = feature_sha
            sensitivity = save_calibration(subset, evaluation) | {"status": "completed"}
        summary = dict(
            audit=detail,
            gene_disjoint=sensitivity,
            primary_selected=primary["selected"],
            primary_model_sha256=model_sha,
            development_lineage_sha256=digest(folder / "development-lineage.csv"),
            input_sha256={name: digest(reagent_folder / name) for name in ("reagents.csv", "evidence.csv")},
            frozen_manifest_sha256=digest(verified / "manifest.csv"),
            test_responses_decoded=0,
        )
        counts.update(development_cells=len(dev), test_responses_decoded=0, disjoint_genes=len(retained))
        save_json(folder / "summary.json", summary)
    return summary
