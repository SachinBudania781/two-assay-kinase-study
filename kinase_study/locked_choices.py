"""Generate pre-reveal choices from registered, masked inputs in a file-denied worker."""

from dataclasses import replace
from itertools import combinations, product
import gzip
import json
from pathlib import Path
import subprocess
import sys

import numpy as np

from .calibrate import quartile_queries
from .controls import b_leaders, diverse_pair
from .covariance import Prior
from .informer import informer_search
from .primary_policies import Action, DevelopmentSite, POLICIES, covariance, primary
from .probe_search import score_queries, site_model
from .purchase_pipeline import _no_file_access, canonical, cell, checksum, site_plan
from .secondary_policies import allocate, hidden_design, selection


def make_case(spec, fit, branch_name):
    rows = spec["rows"]
    chem, rank, contact = [np.asarray(x) for x in spec["branches"]]
    signal = {
        "full": (chem, rank, contact),
        "chemistry": (chem,) * 3,
        "contact": (contact,) * 3,
        "rank": (rank,) * 3,
        "wt": (rank,) * 3,
        "chemistry_rank": ((chem + rank) / 2,) * 3,
        "shuffle": (chem, rank, np.asarray(spec["shuffled_contact"])),
    }[branch_name]

    def make(parameters):
        m = site_model(rows, parameters, fit["rho"], fit["eta"], branches=signal)
        if branch_name == "wt":
            return Prior(np.array([r["wt"] for r in rows]), m.latent, m.noise)
        return m

    menus = {p: [i for i, r in enumerate(rows) if r["panel"] == p] for p in ("A", "B")}
    return DevelopmentSite(
        rows,
        spec["targets"],
        menus,
        [r["compound"] for r in rows],
        make(fit),
        {g: make(f) for g, f in fit["outer_fold_models"].items()},
        signal,
        fit,
    )


def fixed(case, targets, panel, q):
    _, u = score_queries(
        case.model.mean, covariance(case.model), targets, np.asarray([q])
    )
    return Action(panel, tuple(q), float(u[0]))


def generate(inputs):
    cases, gains, choices = {}, {}, {p: {} for p in POLICIES}
    policies, summaries, bounds, pair_utilities = {}, {}, {}, {}
    model_hash = checksum({k: v for k, v in inputs.items() if k != "sites"})

    def add(name, site, spec):
        policies.setdefault(name, {})[site] = spec

    for site, spec in sorted(inputs["sites"].items()):
        case = make_case(spec, inputs["primary"], "full")
        cases[site] = case
        targets, menus = case.targets, case.menus
        for tag, (t, m) in (
            ("main", (targets, menus)),
            ("hidden", hidden_design(case)),
        ):
            actions, base, gaps, mixed_gaps, reason, mixed_n, _ = selection(case, t, m)
            for key, act in actions.items():
                add(tag + "/" + key, site, site_plan(case, t, m, act))
            summaries.setdefault(tag, {})[site] = dict(
                prior=base,
                refit_A_minus_B=gaps,
                refit_AB_minus_B=mixed_gaps,
                reason=reason,
                mixed_pair_count=mixed_n,
            )
            if tag == "main":
                gains[site] = base
                for p in POLICIES:
                    choices[p][site] = actions[p]
                b, a = actions["optimized_b"], actions["best_a"]
                bounds[site] = dict(
                    U0=base,
                    U_B=b.utility,
                    U_A=a.utility,
                    A_minus_B=a.utility - b.utility,
                    expected_gated_gain=actions["gated_a_or_b"].utility - b.utility,
                    perfect_information_ceiling=15 - b.utility,
                    screen=actions["gated_a_or_b"].screen,
                )
            ordered = {p: sorted(q, key=case.ids.__getitem__) for p, q in m.items()}
            for arm, qs in [
                ("A", combinations(ordered["A"], 2)),
                ("B", combinations(ordered["B"], 2)),
                ("AB", product(ordered["A"], ordered["B"])),
            ]:
                q = np.asarray(list(qs))
                _, u = score_queries(case.model.mean, covariance(case.model), t, q)
                pair_utilities.setdefault(site, {})[tag + "/" + arm] = dict(
                    menu_ids={
                        p: [case.ids[i] for i in idx] for p, idx in ordered.items()
                    },
                    order="lexical combinations or A-major Cartesian",
                    credits=u.tolist(),
                )
        for p in ("A", "B"):
            idx = menus[p]
            for name, q in [
                ("quartile", quartile_queries(case.rows, p)),
                ("diverse", diverse_pair(idx, case.ids, case.branches[0])),
            ]:
                add(
                    name + "/" + p,
                    site,
                    site_plan(case, targets, menus, fixed(case, targets, p, q)),
                )
            # Equivalent to enumerating every two-read policy; the support order is deterministic.
            menu = sorted(idx, key=case.ids.__getitem__)
            add(
                "uniform/" + p,
                site,
                dict(
                    cells=[cell(case.rows[i]) for i in menu],
                    budget_per_realization=2,
                    enumeration="all unordered pairs in listed order",
                    denominator=len(menu) * (len(menu) - 1) // 2,
                    prior_ref="main/optimized_b",
                    full_prior_input=checksum(spec),
                ),
            )
        add(
            "two_b_leaders",
            site,
            site_plan(case, targets, menus, fixed(case, targets, "B", b_leaders(case))),
        )
        for key, values in [
            ("zero_wt", [r["wt"] for r in case.rows]),
            ("zero_fitted", case.model.mean),
        ]:
            null = replace(
                case,
                model=Prior(np.asarray(values), case.model.latent, case.model.noise),
            )
            add(
                key,
                site,
                dict(
                    purchases=[],
                    target_cells=[cell(case.rows[i]) for i in targets],
                    prior_means=null.model.mean[targets].tolist(),
                    budget=0,
                ),
            )
        binary_map = {cid: i for i, cid in enumerate(inputs["binary_compounds"])}
        b = menus["B"]
        profiles = np.asarray(inputs["binary_profiles"])[
            :, [binary_map[case.ids[i]] for i in b]
        ]
        t = [b.index(i) for i in targets]
        q, u, n = informer_search(profiles, range(len(b)), t, [case.ids[i] for i in b])
        add(
            "boise_style",
            site,
            dict(
                purchases=[cell(case.rows[b[i]]) for i in q],
                budget=2,
                target_cells=[cell(case.rows[i]) for i in targets],
                prior_activity=profiles[:, t].mean(axis=0).tolist(),
                profile_sha256=checksum(profiles.tolist()),
                expected_top2_hits=u,
                candidate_pairs=n,
            ),
        )
        for label in (
            "rank",
            "wt",
            "chemistry",
            "contact",
            "chemistry_rank",
            "shuffle",
            "gene_disjoint",
            "catalog",
            "scaffold_held_out",
        ):
            fit = (
                inputs["disjoint"]
                if label == "gene_disjoint"
                else inputs["scaffold_models"][spec["scaffold_model"]]
                if label == "scaffold_held_out"
                else inputs["primary"]
            )
            branch = (
                label
                if label
                in ("rank", "wt", "chemistry", "contact", "chemistry_rank", "shuffle")
                else "full"
            )
            c = case if label == "catalog" else make_case(spec, fit, branch)
            t = spec["catalog"] if label == "catalog" else targets
            a, best_b, gated, gaps, reason, _ = primary(
                c.model, c.refits, t, menus, c.ids
            )
            for key, act in [
                ("best_a", a),
                ("optimized_b", best_b),
                ("gated_a_or_b", gated),
            ]:
                add(label + "/" + key, site, site_plan(c, t, menus, act))
            for key in POLICIES:
                main = choices[key][site]
                add(
                    label + "/fixed_" + key,
                    site,
                    site_plan(c, t, menus, fixed(c, t, main.screen, main.cells)),
                )
            summaries.setdefault(label, {})[site] = dict(
                reason=reason, refit_A_minus_B=gaps
            )
    for unique in (False, True):
        for chooser, rule in product(POLICIES, repeat=2):
            funded = allocate(cases, choices[chooser], gains, unique_genes=unique)
            if len(funded) != 3:
                raise ValueError("Restricted batch cannot fund three sites")
            for site, c in cases.items():
                act = (
                    choices[rule][site]
                    if site in funded
                    else Action("none", (), gains[site])
                )
                add(
                    f"batch/{int(unique)}/{chooser}/{rule}",
                    site,
                    site_plan(c, c.targets, c.menus, act),
                )
    # Fixed-action economic replay under a common panel allowance. Charge setup once
    # per screen/compound. Purchasing a run never grants uncommitted cell values.
    cost_ledger = {}
    for rule in POLICIES:
        for relative, setup in product((0.5, 1.0, 2.0), (0.0, 0.5, 1.0)):
            key = f"cost/{rule}/A{relative}/setup{setup}"
            remaining = 2 * len(cases)
            funded, paid = set(), set()
            ledger = []
            while True:
                feasible = []
                for site, c in cases.items():
                    if site in funded:
                        continue
                    action = choices[rule][site]
                    compounds = {(c.rows[i]["panel"], c.ids[i]) for i in action.cells}
                    price = sum(
                        relative if screen == "A" else 1.0 for screen, _ in compounds
                    ) + setup * len(compounds - paid)
                    if price <= remaining:
                        gain = action.utility - gains[site]
                        row = c.rows[0]
                        feasible.append(
                            (
                                -(gain / price),
                                row["gene"],
                                int(row["position"]),
                                row["alt"],
                                site,
                                price,
                                compounds,
                            )
                        )
                if not feasible:
                    break
                *_, site, price, compounds = min(feasible)
                funded.add(site)
                remaining -= price
                paid.update(compounds)
                ledger.append(dict(site=site, charged=price, remaining=remaining))
            cost_ledger[key] = ledger
            for site, c in cases.items():
                act = (
                    choices[rule][site]
                    if site in funded
                    else Action("none", (), gains[site])
                )
                add(key, site, site_plan(c, c.targets, c.menus, act))
    digests = {}
    for policy, sites in policies.items():
        manifest = {
            s: {
                "masked_site_sha256": checksum(inputs["sites"][s]),
                "policy": policy,
                "model_bundle_sha256": model_hash,
            }
            for s in sites
        }
        priors = {
            s: {
                k: v
                for k, v in row.items()
                if k
                in (
                    "prior",
                    "prior_means",
                    "prior_activity",
                    "prior_ref",
                    "full_prior_input",
                )
            }
            for s, row in sites.items()
        }
        digests[policy] = dict(
            actions_sha256=checksum(sites),
            inputs_sha256=checksum(manifest),
            priors_sha256=checksum(priors),
            input_manifest=manifest,
        )
    n = len(cases)
    switched = sum(r["screen"] == "A" for r in bounds.values())
    return dict(
        input_sha256=checksum(inputs),
        policies=policies,
        hashes=digests,
        gate=summaries,
        full_utilities=pair_utilities,
        cost_ledger=cost_ledger,
        pre_reveal=dict(
            sites=bounds,
            N=n,
            g=switched,
            fraction_selecting_A=switched / n,
            fraction_over_main_margin=sum(r["A_minus_B"] > 0.5 for r in bounds.values())
            / n,
            model_free_primary_ceiling=15 * switched / n,
        ),
    )


def isolated(inputs):
    proc = subprocess.run(
        [sys.executable, "-B", "-m", "kinase_study.locked_choices", "--worker"],
        cwd=Path(__file__).resolve().parents[1],
        input=canonical(inputs),
        stdout=subprocess.PIPE,
        check=True,
    )
    return json.loads(proc.stdout)


if __name__ == "__main__":
    if sys.argv[1:] == ["--worker"]:
        sys.addaudithook(_no_file_access)
        sys.stdout.buffer.write(
            canonical(generate(json.loads(sys.stdin.buffer.read())))
        )
    else:
        import argparse

        parser = argparse.ArgumentParser(description=__doc__)
        parser.add_argument("registered_inputs", type=Path)
        parser.add_argument("output", type=Path)
        options = parser.parse_args()
        inputs = json.loads(gzip.decompress(options.registered_inputs.read_bytes()))
        result = isolated(inputs)
        with options.output.open("xb") as stream:
            stream.write(gzip.compress(canonical(result), mtime=0))
        print(json.dumps(result["pre_reveal"], indent=2))
