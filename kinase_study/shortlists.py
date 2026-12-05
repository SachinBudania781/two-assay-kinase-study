"""Freeze outcome-masked purchase menus and the six strongest eligible native wild types."""

from collections import Counter, defaultdict
from decimal import Decimal
from functools import lru_cache
from hashlib import sha256
from statistics import mean

from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

from .chemistry import MENU, rank_key, site_key
from .storage import current, digest, read_rows, save_json, stage, table

SCOPES = ("measured", "catalog")
BANK = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
FROZEN = (
    "scope partition gene accession ref position alt variant a_id b_id "
    + MENU
    + " target_status wt_rank shortlisted menu_set wt_profile nearest_measured nearest_purchasable "
    "scaffold_measured scaffold_purchasable supplied_smiles supplied_key source_refseq wt_refseq "
    "variant_bounds wt_bounds native_endpoint native_flagged same_batch experimental_run_id"
)
SITE = (
    "scope site gene partition status a_menu b_menu b_only anchors menu_set wt_profile sixth_tied "
    "wt_min wt_max wt_span at_zero at_hundred"
)


def signature(values):
    return sha256("\n".join(values).encode()).hexdigest()


@lru_cache(maxsize=1024)
def features(smiles):
    mol = Chem.MolFromSmiles(smiles)
    return BANK.GetFingerprint(mol), MurckoScaffold.MurckoScaffoldSmiles(mol=mol)


def distances(target, sources):
    fp, scaffold = features(target)
    refs = [features(s) for s in sources]
    return (
        max(DataStructs.BulkTanimotoSimilarity(fp, [v[0] for v in refs])),
        int(bool(scaffold) and any(v[1] == scaffold for v in refs)),
    )


def freeze(s, menu, scope, partition, structures, measured):
    a = [r for r in menu if r["panel"] == "A" and r["purchase"] == "eligible"]
    b = [r for r in menu if r["panel"] == "B" and r["purchase"] == "eligible"]
    aa, bb = ({(r["compound"], r["parent"]) for r in rows} for rows in (a, b))
    targets = sorted(
        (r for r in menu if r["panel"] == "B" and r[scope + "_target"] == "eligible"), key=rank_key
    )
    anchors = len(aa & bb)
    rejected = []
    if anchors < 2:
        rejected.append("fewer_than_two_identity_anchors")
    if len(a) < 2:
        rejected.append("fewer_than_two_a_purchases")
    if len(b) < 2:
        rejected.append("fewer_than_two_b_purchases")
    if len(targets) < 6:
        rejected.append("fewer_than_six_b_only_parents")
    six = [] if rejected else targets[:6]
    ranks = {(r["source"], r["variant_cell"]): i for i, r in enumerate(targets, 1)}
    parents = sorted(r["parent"] for r in six)
    profile = sorted(r["parent"] + "=" + format(Decimal(r["wt_native"]).normalize(), "f") for r in six)
    wts = [Decimal(r["wt_native"]) for r in six]
    site = dict(
        site=site_key(s),
        scope=scope,
        gene=s["gene"],
        partition=partition,
        status="|".join(rejected) or "eligible",
        a_menu=len(a),
        b_menu=len(b),
        b_only=len(targets),
        anchors=anchors,
        menu_set=signature(parents) if six else "",
        wt_profile=signature(profile) if six else "",
        sixth_tied=int(
            bool(six)
            and len(targets) > 6
            and Decimal(targets[5]["wt_native"]) == Decimal(targets[6]["wt_native"])
        ),
        wt_min=min(wts, default=""),
        wt_max=max(wts, default=""),
        wt_span=max(wts) - min(wts) if six else "",
        at_zero=wts.count(0),
        at_hundred=wts.count(100),
    )
    source_smiles = [structures["A", r["compound"], ""] for r in a]
    manifest = []
    for r in menu:
        rank = ranks.get((r["source"], r["variant_cell"])) if r["panel"] == "B" else None
        chosen = bool(six and rank and rank <= 6)
        f = (
            r
            | {k: s[k] for k in ("gene", "accession", "ref", "position", "alt", "variant", "a_id", "b_id")}
            | dict(
                scope=scope,
                partition=partition,
                target_status=r[scope + "_target"],
                wt_rank=rank or "",
                shortlisted=int(chosen),
                menu_set=site["menu_set"],
                wt_profile=site["wt_profile"],
            )
        )
        if chosen:
            smi = structures["B", r["compound"], r["salt"]]
            f["nearest_measured"], f["scaffold_measured"] = distances(smi, measured)
            f["nearest_purchasable"], f["scaffold_purchasable"] = distances(smi, source_smiles)
        manifest.append(f)
    return site, manifest


def describe(sites, records):
    eligible = [r for r in sites if r["status"] == "eligible"]
    menus = Counter(r["menu_set"] for r in eligible)
    profiles = Counter(r["wt_profile"] for r in eligible)
    chosen = [r for r in records if r["shortlisted"]]
    return dict(
        candidates=len(sites),
        sites=len(eligible),
        genes=sorted({r["gene"] for r in eligible}),
        exclusions=dict(Counter(r["status"] for r in sites if r["status"] != "eligible")),
        a_menu_sizes=dict(Counter(r["a_menu"] for r in eligible)),
        b_menu_sizes=dict(Counter(r["b_menu"] for r in eligible)),
        target_counts=dict(Counter(r["b_only"] for r in eligible)),
        distinct_targets=len({r["parent"] for r in chosen}),
        distinct_six_drug_sets=len(menus),
        repeated_sets=sum(n > 1 for n in menus.values()),
        sites_in_repeated_sets=sum(n for n in menus.values() if n > 1),
        distinct_wt_profiles=len(profiles),
        repeated_wt_profiles=sum(n > 1 for n in profiles.values()),
        sites_in_repeated_wt_profiles=sum(n for n in profiles.values() if n > 1),
        tied_sixth_boundary=sum(r["sixth_tied"] for r in eligible),
        sites_with_wt_span_at_least_20=sum(r["wt_span"] >= 20 for r in eligible),
        wt_zero_targets=sum(r["at_zero"] for r in eligible),
        wt_hundred_targets=sum(r["at_hundred"] for r in eligible),
        mean_nearest_measured=mean(r["nearest_measured"] for r in chosen) if chosen else None,
        mean_nearest_purchasable=mean(r["nearest_purchasable"] for r in chosen) if chosen else None,
        exact_measured_scaffold_targets=sum(r["scaffold_measured"] for r in chosen),
        exact_purchasable_scaffold_targets=sum(r["scaffold_purchasable"] for r in chosen),
    )


def run(root):
    chem = current(root, "chemistry")
    select_file = current(root, "select") / "selection.csv"
    ref_file = current(root, "kirhub") / "reference.csv"
    refs = {(r["gene"], r["ref"], r["position"]) for r in read_rows(ref_file)}
    menus = defaultdict(list)
    for r in read_rows(chem / "menu.csv"):
        menus[r["site"]].append(r)
    ids = list(read_rows(chem / "identities.csv"))
    structures = {
        (r["panel"], r["compound"], r["salt"]): r["parent_smiles"] for r in ids if r["status"] == "valid"
    }
    deposited = {(r["panel"], r["row"]): r for r in ids}
    reagent_file = current(root, "reagents") / "reagents.csv"
    proteins = {r["id"]: r for r in read_rows(reagent_file)}
    measured = sorted({r["parent_smiles"] for r in ids if r["measured"] == "1" and r["status"] == "valid"})
    sites, records = [], []
    for s in read_rows(select_file):
        if s["status"] != "pass":
            continue
        split = "development" if (s["gene"], s["ref"], s["position"]) in refs else "test"
        for scope in SCOPES:
            site, manifest = freeze(s, menus[site_key(s)], scope, split, structures, measured)
            for r in manifest:
                d = deposited.get((r["panel"], r["identity_row"]), {})
                v = proteins[r["reagent"]]
                r.update(
                    supplied_smiles=d.get("smiles", ""),
                    supplied_key=d.get("supplied_key", ""),
                    source_refseq=v["variant_refseq"],
                    wt_refseq=v["wt_refseq"],
                    variant_bounds=v["variant_bounds"],
                    wt_bounds=v["wt_bounds"],
                    native_endpoint="percent control",
                    native_flagged=0,
                    same_batch=1 if r["panel"] == "B" else "",
                    experimental_run_id="",
                )
            sites.append(site)
            records.extend(manifest)
    with stage(root, "shortlists") as (folder, _, counts):
        for name, fields, data in (("sites.csv", SITE, sites), ("manifest.csv", FROZEN, records)):
            with table(folder / name, fields) as out:
                out.writerows(data)
        with table(
            folder / "shortlists.csv",
            "scope partition site wt_rank compound full parent wt_native source batch wt_cell variant_cell",
        ) as out:
            for r in sorted(
                (v for v in records if v["shortlisted"]), key=lambda v: (v["scope"], v["site"], v["wt_rank"])
            ):
                out.writerow({k: r[k] for k in out.fieldnames})
        stats = {}
        for scope in SCOPES:
            parts = {}
            for split in ("development", "test"):
                parts[split] = describe(
                    [r for r in sites if r["scope"] == scope and r["partition"] == split],
                    [r for r in records if r["scope"] == scope and r["partition"] == split],
                )
            train, test = set(parts["development"]["genes"]), set(parts["test"]["genes"])
            parts.update(
                shared_genes=sorted(train & test),
                development_only_genes=sorted(train - test),
                primary_policy_budget=2 * parts["test"]["sites"],
                # Outer leave-one-gene-out plus an inner held-out gene and a remaining fit gene.
                coverage_mode="feasibility_only"
                if not parts["test"]["sites"]
                else "wt_only_descriptive"
                if len(train) < 3
                else "eligible_for_kinase_held_out_fitting",
            )
            stats[scope] = parts
        by_scope = {
            scope: {r["site"]: r for r in sites if r["scope"] == scope and r["status"] == "eligible"}
            for scope in SCOPES
        }
        m, c = by_scope["measured"], by_scope["catalog"]
        changed = [s for s in m.keys() & c.keys() if m[s]["menu_set"] != c[s]["menu_set"]]
        summary = dict(
            coverage=stats,
            catalog_sensitivity=dict(
                lost_sites=sorted(m.keys() - c.keys()),
                gained_sites=sorted(c.keys() - m.keys()),
                changed_six_drug_sets=len(changed),
                changed_sets_by_partition=dict(Counter(m[s]["partition"] for s in changed)),
            ),
            inputs={
                f.name: digest(f)
                for f in (chem / "identities.csv", chem / "menu.csv", select_file, ref_file, reagent_file)
            },
            frozen_sha256={n: digest(folder / n) for n in ("sites.csv", "manifest.csv", "shortlists.csv")},
        )
        counts.update(
            test=stats["measured"]["test"]["sites"], development=stats["measured"]["development"]["sites"]
        )
        save_json(folder / "summary.json", summary)
    return summary
