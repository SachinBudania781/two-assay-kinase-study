"""Compare the independent native reconstruction with the frozen records."""

from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory
import json

from . import native_mask, verification_parser
from .storage import current, digest, read_rows, save_json, source, stage, table


def agree(label, expected, observed):
    if expected == observed:
        return
    if isinstance(expected, dict) and isinstance(observed, dict):
        for k in sorted(expected.keys() | observed.keys(), key=str):
            if expected.get(k) != observed.get(k) or k not in expected or k not in observed:
                raise ValueError(f"{label} mismatch at {k}: {expected.get(k)} vs {observed.get(k)}")
    raise ValueError(f"{label} differs between parsers")


def row_key(r):
    return r["site"], r["panel"], r["source"], r["variant_cell"]


def run(root):
    rf, chem, frozen = (current(root, n) for n in ("reagents", "chemistry", "shortlists"))
    info = list(read_rows(rf / "reagents.csv"))
    with TemporaryDirectory(dir=root, prefix="native-mask-") as tmp:
        folder = Path(tmp)
        native_mask.project(root, folder)
        mask_hashes = {p.name: digest(p) for p in sorted(folder.iterdir())}
        measured, pairs, ref, catalog, menus, sites, lists = verification_parser.reconstruct(
            folder, source(root, "molecules.sdf"), info
        )
    agree(
        "measured source IDs and row counts",
        dict(measured),
        {r["compound"]: int(r["native_numeric_rows"]) for r in read_rows(chem / "measured.csv")},
    )
    pair_key = lambda id_, r: (id_, r["compound"], r["batch"], r["source"], r["wt_cell"], r["variant_cell"])
    agree(
        "native paired cells",
        Counter(pair_key(k, r) for k, rows in pairs.items() for r in rows),
        Counter(pair_key(r["id"], r) for r in read_rows(rf / "evidence.csv")),
    )
    agree(
        "KIRHub reference positions",
        ref,
        {(r["gene"], r["ref"], r["position"]) for r in read_rows(current(root, "kirhub") / "reference.csv")},
    )
    agree(
        "catalog identities and quarantine",
        {
            (panel, c, salt, e["row"]): (
                e["full"],
                e["parent"],
                e["status"],
                sorted(e["keys"]),
                sorted(e["parents"]),
            )
            for (panel, c, salt), group in catalog.items()
            for e in group
        },
        {
            (r["panel"], r["compound"], r["salt"], r["row"]): (
                r["full"],
                r["parent"],
                r["status"],
                sorted(filter(None, r["possible_keys"].split("|"))),
                sorted(filter(None, r["possible_parents"].split("|"))),
            )
            for r in read_rows(chem / "identities.csv")
        },
    )
    fields = (
        "compound",
        "batch",
        "wt_cell",
        "full",
        "parent",
        "purchase",
        "measured_target",
        "catalog_target",
        "measured_matches",
        "catalog_matches",
    )

    def decision(r):
        return (Decimal(r["wt_native"]), *(r[k] for k in fields))

    original_menu = list(read_rows(chem / "menu.csv"))
    agree(
        "native WT and every purchase/target decision",
        {k: decision(r) for k, r in menus.items()},
        {row_key(r): decision(r) for r in original_menu},
    )
    agree("menu row cardinality", len(menus), len(original_menu))
    totals = Counter(
        "/".join((r["panel"], field, r[field]))
        for r in menus.values()
        for field in ("purchase", "measured_target", "catalog_target")
    )
    agree(
        "decision and exclusion counts",
        dict(totals),
        json.loads((chem / "summary.json").read_text())["decisions"],
    )
    site_rows = list(read_rows(frozen / "sites.csv"))
    published_sites = {
        (r["scope"], r["site"]): (
            r["partition"],
            r["status"],
            *(int(r[k]) for k in ("a_menu", "b_menu", "b_only", "anchors")),
        )
        for r in site_rows
    }
    agree("site row cardinality", len(sites), len(site_rows))
    agree("site eligibility, partitions, menu sizes and anchor counts", sites, published_sites)
    native_ranks = {}
    site_by_key = {(r["scope"], r["site"]): r for r in site_rows}
    for scope, site in sites:
        eligible = [
            (key, r) for key, r in menus.items() if key[0] == site and r[scope + "_target"] == "eligible"
        ]
        eligible.sort(key=lambda item: (Decimal(item[1]["wt_native"]), item[1]["full"], item[1]["compound"]))
        for rank, (key, r) in enumerate(eligible, 1):
            native_ranks[scope, key] = str(rank)
        eligible_site = sites[scope, site][1] == "eligible"
        readings = [Decimal(r["wt_native"]) for _, r in eligible]
        pinned = site_by_key[scope, site]
        agree(
            "tie at sixth position",
            bool(eligible_site and len(readings) > 6 and readings[5] == readings[6]),
            pinned["sixth_tied"] == "1",
        )
        if eligible_site:
            agree(
                "WT span and saturation",
                (readings[5] - readings[0], readings[:6].count(0), readings[:6].count(100)),
                (Decimal(pinned["wt_span"]), int(pinned["at_zero"]), int(pinned["at_hundred"])),
            )
    manifest = list(read_rows(frozen / "manifest.csv"))
    agree(
        "frozen manifest row counts",
        Counter((scope, key) for scope in ("measured", "catalog") for key in menus),
        Counter((r["scope"], row_key(r)) for r in manifest),
    )
    for r in manifest:
        key = row_key(r)
        scope = r["scope"]
        rank = native_ranks.get((scope, key), "")
        agree("frozen manifest decision", decision(menus[key]), decision(r))
        agree("frozen target rank", rank, r["wt_rank"])
        agree(
            "frozen shortlist flag",
            bool(rank and int(rank) <= 6 and sites[scope, r["site"]][1] == "eligible"),
            r["shortlisted"] == "1",
        )
        agree("frozen target status", menus[key][scope + "_target"], r["target_status"])
    short = defaultdict(list, {k: [] for k in sites})
    for r in read_rows(frozen / "shortlists.csv"):
        entries = short[r["scope"], r["site"]]
        agree("shortlist rank", len(entries) + 1, int(r["wt_rank"]))
        entries.append(
            (
                r["compound"],
                r["full"],
                r["parent"],
                Decimal(r["wt_native"]),
                r["source"],
                r["batch"],
                r["wt_cell"],
                r["variant_cell"],
            )
        )
    agree("ordered six and source cells", lists, dict(short))
    freeze_summary = json.loads((frozen / "summary.json").read_text())
    for scope in ("measured", "catalog"):
        for split in ("development", "test"):
            kk = [k for k, row in sites.items() if k[0] == scope and row[0] == split and row[1] == "eligible"]
            sets = Counter(frozenset(x[2] for x in lists[k]) for k in kk)
            profiles = Counter(frozenset((x[2], x[3]) for x in lists[k]) for k in kk)
            s = freeze_summary["coverage"][scope][split]
            agree(
                "coverage and dependence",
                (
                    len(kk),
                    sorted({k[1].split(":")[0] for k in kk}),
                    len(sets),
                    len(profiles),
                    sum(n for n in sets.values() if n > 1),
                    sum(n for n in profiles.values() if n > 1),
                ),
                (
                    s["sites"],
                    s["genes"],
                    s["distinct_six_drug_sets"],
                    s["distinct_wt_profiles"],
                    s["sites_in_repeated_sets"],
                    s["sites_in_repeated_wt_profiles"],
                ),
            )
    locked = freeze_summary["frozen_sha256"]
    agree("frozen file digests", locked, {name: digest(frozen / name) for name in locked})
    with stage(root, "verify") as (folder, _, counts):
        outputs = [
            (
                "ordered-ids.csv",
                "scope partition site wt_rank compound",
                read_rows(frozen / "shortlists.csv"),
            ),
            (
                "site-coverage.csv",
                "scope site gene partition status a_menu b_menu b_only anchors menu_set wt_profile sixth_tied",
                site_rows,
            ),
            (
                "chemical-exclusions.csv",
                "site panel compound salt source variant_cell purchase measured_target catalog_target measured_matches catalog_matches",
                [
                    r
                    for r in original_menu
                    if r["purchase"] != "eligible"
                    or (
                        r["panel"] == "B"
                        and any(r[k] != "eligible" for k in ("measured_target", "catalog_target"))
                    )
                ],
            ),
        ]
        for name, fields, rows in outputs:
            with table(folder / name, fields) as out:
                out.writerows({k: r[k] for k in out.fieldnames} for r in rows)
        counts.update(
            native_pair_cells=sum(map(len, pairs.values())),
            chemical_records=sum(map(len, catalog.values())),
            kirhub_reference_positions=len(ref),
            site_compound_decisions=len(menus),
            verified_manifest_rows=len(manifest),
            site_scenarios=len(sites),
            verified_ranked_targets=sum(map(len, lists.values())),
        )
        report = dict(
            agreement="pass",
            counts=dict(counts),
            frozen_sha256=locked,
            masked_input_sha256=mask_hashes,
            public_csv_sha256={p.name: digest(p) for p in sorted(folder.glob("*.csv"))},
            audit_code_sha256={
                m.__name__: digest(Path(m.__file__)) for m in (native_mask, verification_parser)
            },
        )
        save_json(folder / "summary.json", report)
    return report
