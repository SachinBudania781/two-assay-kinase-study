"""Independently check committed economic policies and summarize their fixed-panel grades."""

from itertools import product
from math import fsum
from statistics import mean

from .locked_analysis import paired_site

PRIMARY_RULES = ("optimized_b", "gated_a_or_b")


def verify_cost(locked, masked, rule, relative, setup):
    """Replay the registered greedy order using integer half-units for exact budget arithmetic."""
    prefix = f"cost/{rule}/A{relative}/setup{setup}"
    plans = locked["policies"]
    candidates = {}
    for site, spec in masked["sites"].items():
        rows = {(r["panel"], r["source"], r["variant_cell"]): r for r in spec["rows"]}
        purchases = plans[f"main/{rule}"][site]["purchases"]
        selected = [rows[tuple(c)] for c in purchases]
        gain = (
            plans[f"main/{rule}"][site]["expected_credit"]
            - locked["pre_reveal"]["sites"][site]["U0"]
        )
        first = selected[0]
        key = first["gene"], int(first["position"]), first["alt"]
        compounds = {(r["panel"], r["compound"]) for r in selected}
        candidates[site] = (key, compounds, purchases, gain)

    paid = set()
    remaining = 2 * 2 * len(candidates)
    ledger, funded = [], set()
    for expected in locked["cost_ledger"][prefix]:
        eligible = []
        for site, (key, compounds, _, gain) in candidates.items():
            if site in funded:
                continue
            units = sum(int(2 * relative) if screen == "A" else 2 for screen, _ in compounds)
            new_setup = compounds - paid
            units += int(2 * setup) * len(new_setup)
            if units <= remaining:
                eligible.append((-(gain / (units / 2)), key, site, units, new_setup))
        if not eligible:
            raise ValueError(f"Committed {prefix} cannot afford its next site")
        _, _, site, units, fresh = min(eligible)
        _, compounds, purchases, expected_gain = candidates[site]
        if site != expected["site"] or expected["charged"] != units / 2:
            raise ValueError(f"Wrong greedy choice or charge in {prefix}")
        remaining -= units
        if expected["remaining"] != remaining / 2 or plans[prefix][site]["purchases"] != purchases:
            raise ValueError(f"Wrong budget or action in {prefix}")
        ledger.append(
            dict(
                expected,
                paid_cells=purchases,
                newly_set_up=sorted(fresh),
                reused_setup=sorted(compounds & paid),
                expected_gain=expected_gain,
            )
        )
        funded.add(site)
        paid.update(compounds)
    for site, (_, compounds, _, _) in candidates.items():
        if site in funded:
            continue
        units = sum(int(2 * relative) if p == "A" else 2 for p, _ in compounds)
        units += int(2 * setup) * len(compounds - paid)
        if units <= remaining or plans[prefix][site]["purchases"]:
            raise ValueError(f"Incorrectly skipped an affordable bundle in {prefix}")
    return prefix, ledger, remaining / 2, paid


def report_economics(locked, masked, fixed, scores, truth):
    cases, comparisons = {}, []
    n = len(masked["sites"])
    prior_credit = mean(r["U0"] for r in locked["pre_reveal"]["sites"].values())
    for price, setup in product((0.5, 1.0, 2.0), (0.0, 0.5, 1.0)):
        pair = []
        for rule in PRIMARY_RULES:
            name, ledger, remaining, paid = verify_cost(locked, masked, rule, price, setup)
            pair.append(name)
            known = [r["credit"] for r in scores[name].values() if r["credit"] is not None]
            expected = sum(v["expected_credit"] for v in locked["policies"][name].values())
            realized = []
            for site, prediction in fixed[name].items():
                prior = fixed["zero_fitted"][site]
                if prediction["target_cells"] != prior["target_cells"]:
                    raise ValueError("Cost replay and zero-read targets differ")
                native = [truth[tuple(c)] for c in prediction["target_cells"]]
                realized.append(paired_site(prediction["means"], prior["means"], native))
            cases[name] = dict(
                relative_a_price=price,
                per_compound_setup=setup,
                initial_budget=2 * len(masked["sites"]),
                total_cost=2 * len(masked["sites"]) - remaining,
                remaining_budget=remaining,
                funded_sites=len(ledger),
                funded_order=[r["site"] for r in ledger],
                individual_readings=sum(len(r["paid_cells"]) for r in ledger),
                a_readings=sum(c[0] == "A" for entry in ledger for c in entry["paid_cells"]),
                unique_screen_compounds=len(paid),
                reused_screen_compound_instances=sum(len(r["reused_setup"]) for r in ledger),
                setup_charge_saved_by_reuse=setup * sum(len(r["reused_setup"]) for r in ledger),
                planned_panel_mean_credit=expected / n,
                planned_mean_gain_over_prior=expected / n - prior_credit,
                realized_mean_gain_over_prior_bounds=[
                    fsum(r[k] for r in realized) / n for k in ("lower", "upper")
                ],
                complete_case_sites=len(known),
                observed_panel_mean_credit=mean(known)
                if len(known) == len(masked["sites"])
                else None,
                ledger=ledger,
            )
        b, a = pair
        comparisons_at_site = []
        for site, direct in fixed[b].items():
            gated = fixed[a][site]
            if direct["target_cells"] != gated["target_cells"]:
                raise ValueError("Cost comparison targets differ")
            observed = [truth[tuple(c)] for c in direct["target_cells"]]
            comparisons_at_site.append(paired_site(gated["means"], direct["means"], observed))
        comparisons.append(
            dict(
                relative_a_price=price,
                per_compound_setup=setup,
                paired_gain_bounds=[
                    fsum(r[k] for r in comparisons_at_site) / len(masked["sites"])
                    for k in ("lower", "upper")
                ],
                spending_difference=cases[a]["total_cost"] - cases[b]["total_cost"],
                identical_paid_cells=cases[a]["ledger"] == cases[b]["ledger"],
            )
        )
    no_a = all(v["a_readings"] == 0 for v in cases.values())
    same = all(
        locked["policies"][f"main/{PRIMARY_RULES[0]}"][s]["purchases"]
        == locked["policies"][f"main/{PRIMARY_RULES[1]}"][s]["purchases"]
        for s in masked["sites"]
    )
    return dict(
        grid_scenarios=len(comparisons),
        policy_replays=len(cases),
        comparisons=comparisons,
        policies=cases,
        break_even_relative_a_price=None,
        all_prices_tie_for_frozen_primary_actions=no_a and same,
        break_even_status=(
            "No unique crossing: both policies use identical B-only bundles for any A cell price."
            if no_a and same
            else "No price beyond the registered grid was estimated."
        ),
    )
