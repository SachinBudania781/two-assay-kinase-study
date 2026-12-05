"""Pre-unlock precision of the registered whole-kinase interval under synthetic effects."""

from collections import Counter
from itertools import combinations, product
import json
from math import factorial, prod, sqrt
from pathlib import Path

import numpy as np

from .baseline import model_rows, predict
from .development import development_strengths
from .model_data import frozen, observation_key
from .probe_search import load_model
from .purchase_pipeline import checksum
from .storage import digest, read_rows, save_json, stage

DESIGN = Path(__file__).resolve().parents[1] / "fixtures" / "precision-design.json"
PAIR_I, PAIR_J = np.asarray(list(combinations(range(6), 2))).T


def roster(root):
    folder = frozen(root)
    groups = {
        r["site"]: r["gene"] for r in read_rows(folder / "sites.csv")
        if r["scope"] == "measured" and r["partition"] == "test" and r["status"] == "eligible"
    }
    menus = {site: {} for site in sorted(groups)}
    for row in read_rows(folder / "shortlists.csv"):
        if row["scope"] != "measured" or row["partition"] != "test":
            continue
        ranks = menus[row["site"]]
        rank = int(row["wt_rank"])
        if rank in ranks:
            raise ValueError("Repeated masked shortlist rank")
        ranks[rank] = row["compound"]
    ranked = {}
    for site, compounds in menus.items():
        if set(compounds) != set(range(1, 7)) or len(set(compounds.values())) != 6:
            raise ValueError("Expected six distinct targets per site")
        ranked[site] = [compounds[k] for k in range(1, 7)]
    return groups, ranked


def development_residuals(root):
    rows = model_rows(root)
    fitted, model_sha = load_model(root)
    develop = [r for r in rows if r["partition"] == "development" and r["panel"] == "B"]
    keys = {observation_key(r) for r in develop}
    values = development_strengths(root, rows, keys, exact=True)
    residuals = []
    for gene, fold in sorted(fitted["outer_fold_models"].items()):
        subset = [r for r in develop if r["gene"] == gene]
        params = fold["means"]["B"]
        if gene in params["genes"]:
            raise ValueError("Held-out gene present in development ridge")
        for row, fitted_delta in zip(subset, predict(subset, params)):
            delta = (float(values[observation_key(row)]) - row["wt"]) / row["scale"]
            residuals.append(float(delta - fitted_delta))
    if len(residuals) != len(keys):
        raise ValueError("Development residual roster mismatch")
    residuals = np.asarray(residuals)
    scale = residuals.std()
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError("Development residuals need a finite positive scale")
    return (residuals - residuals.mean()) / scale, {
        "calibrated_model_sha256": model_sha, "count": len(residuals),
        "normalized_residual_sd": float(scale), "residual_sha256": checksum(residuals.tolist()),
    }


def pair_credit(ordering, truth):
    pred = np.sign(ordering[..., PAIR_I] - ordering[..., PAIR_J])
    actual = np.sign(truth[..., PAIR_I] - truth[..., PAIR_J])
    return ((1 + pred * actual) / 2).sum(axis=-1)


def synthetic_scores(rng, size, residuals, genes, compounds, settings, design):
    n, width = compounds.shape
    n_compounds = int(compounds.max()) + 1
    n_genes = int(genes.max()) + 1
    shape = size, n, width
    gene_fraction = settings["gene_innovation_fraction"]
    compound_sd = settings["compound_effect_sd"]
    latent = (
        design["truth_wt_rank_weight"] * np.linspace(0.5, -0.5, width)
        + rng.choice(residuals, size=shape)
        + compound_sd * rng.standard_normal((size, n_compounds))[:, compounds]
    )
    step = settings["truth_rounding_step"]
    truth = np.rint(latent / step) * step if step else latent
    arms = []
    for _ in range(2):
        site_noise = sqrt(1 - gene_fraction) * rng.standard_normal(shape)
        gene_noise = sqrt(gene_fraction) * rng.standard_normal((size, n_genes, n_compounds))[
            :, genes[:, None], compounds
        ]
        read_noise = settings["repeat_noise_sd"] * rng.standard_normal(shape)
        compound_noise = compound_sd * rng.standard_normal((size, n_compounds))[:, compounds]
        ordering = latent + design["ranking_innovation_sd"] * (site_noise + gene_noise) + read_noise + compound_noise
        arms.append(pair_credit(ordering, truth))
    return (*arms, pair_credit(truth, truth), (truth[..., PAIR_I] == truth[..., PAIR_J]).mean())


def compositions(groups):
    """Return multiplicities and probabilities for drawing G groups G times."""
    draws = np.array([choice for choice in product(range(groups + 1), repeat=groups) if sum(choice) == groups])
    probability = np.array([
        factorial(groups) / (groups ** groups * prod(factorial(int(n)) for n in row))
        for row in draws
    ])
    return draws, probability


def grouped_intervals(group_sums, sizes, multiplicities, frequencies):
    statistics = (group_sums @ multiplicities.T) / (multiplicities @ sizes)
    order = statistics.argsort(axis=1)
    sorted_estimates = np.take_along_axis(statistics, order, axis=1)
    cumulative = np.take_along_axis(frequencies, order, axis=1).cumsum(axis=1)
    bounds = []
    for q in (0.025, 0.975):
        rank = (cumulative[:, -1] - 1) * q
        lo, hi = rank.astype(int), np.ceil(rank).astype(int)
        left = sorted_estimates[np.arange(len(rank)), (cumulative <= lo[:, None]).sum(axis=1)]
        right = sorted_estimates[np.arange(len(rank)), (cumulative <= hi[:, None]).sum(axis=1)]
        bounds.append(left + (rank - lo) * (right - left))
    return bounds


def probability(mask):
    rate = float(np.mean(mask))
    return {"probability": rate, "monte_carlo_se": sqrt(rate * (1 - rate) / mask.size)}


def summarize(differences, effect, settings, groups, sizes, multiplicities, frequency, design):
    panel = differences.mean(axis=1)
    estimate, se = float(panel.mean()), float(panel.std(ddof=1) / sqrt(len(panel)))
    tolerance = max(design["effect_check_absolute_tolerance"], design["effect_check_mc_standard_errors"] * se)
    if abs(estimate - effect) > tolerance:
        raise ValueError(f"Synthetic effect missed its target: {settings} {effect} generated {estimate}")
    group_sums = np.column_stack([differences[:, groups == g].sum(axis=1) for g in range(len(sizes))])
    lower, upper = grouped_intervals(group_sums, sizes, multiplicities, frequency)
    covered = probability((lower <= effect) & (upper >= effect))
    median_width = float(np.median((upper - lower) / 2))
    margin = design["practical_margin"]
    worthwhile = lower > margin
    excludes = upper < margin
    lo, hi = design["coverage_allowed"]
    return {
        "target_effect": effect, "realized_effect": estimate, "effect_monte_carlo_se": se,
        "coverage": covered, "median_interval_half_width": median_width,
        "lower_limit_above_margin": probability(worthwhile),
        "upper_limit_below_margin": probability(excludes),
        "margin_unresolved": probability(~(worthwhile | excludes)),
        "coverage_outside_registered_range": not lo <= covered["probability"] <= hi,
        "half_width_exceeds_registered_limit": effect == margin and median_width > design["half_width_allowed_at_margin"],
    }


def simulate(residuals, genes, compounds, design):
    axes = design["scenario_grid"]
    size = design["panels_per_setting"]
    multiplicities, weights = compositions(len(set(genes)))
    sizes = np.bincount(genes)
    results = []
    for scenario, levels in enumerate(product(*axes.values())):
        settings = dict(zip(axes, levels))
        pilot, panels, resamples, switches = [
            np.random.default_rng(np.random.SeedSequence([design["simulation_seed"], scenario, stream]))
            for stream in range(4)
        ]
        b, g, ceiling, _ = synthetic_scores(pilot, design["pilot_panels"], residuals, genes, compounds, settings, design)
        improvements = (ceiling - g).mean(axis=1)
        capacity = float(improvements.mean())
        pilot_se = float(improvements.std(ddof=1) / sqrt(len(improvements)))
        b, g, ceiling, tie_rate = synthetic_scores(panels, size, residuals, genes, compounds, settings, design)
        frequency = resamples.multinomial(design["bootstrap_draws"], weights, size=size)
        replace = switches.random(b.shape)
        for effect in design["mean_credit_effects"]:
            if not 0 <= effect < capacity:
                raise ValueError(f"The pilot cannot generate the planned effect: {settings} {effect}")
            chance = effect / capacity
            differences = np.where(replace < chance, ceiling, g) - b
            row = summarize(differences, effect, settings, genes, sizes, multiplicities, frequency, design)
            results.append(settings | row | {
                "truth_pair_tie_fraction": float(tie_rate), "pilot_repair_capacity": capacity,
                "pilot_repair_capacity_mc_se": pilot_se, "repair_probability": chance,
            })
    return results


def run(root):
    design = json.loads(DESIGN.read_text(encoding="utf-8"))
    groups, menus = roster(root)
    counts = dict(sorted(Counter(groups.values()).items()))
    if len(counts) != 3:
        raise ValueError("This design is locked to the three-gene roster")
    names = {name: i for i, name in enumerate(counts)}
    recurrence = Counter(compound for menu in menus.values() for compound in menu)
    ids = {name: i for i, name in enumerate(sorted(recurrence))}
    genes = np.array([names[groups[s]] for s in menus])
    compounds = np.array([[ids[c] for c in menu] for menu in menus.values()])
    residuals, provenance = development_residuals(root)
    scenarios = simulate(residuals, genes, compounds, design)
    bad_coverage = sum(r["coverage_outside_registered_range"] for r in scenarios)
    bad_width = sum(r["half_width_exceeds_registered_limit"] for r in scenarios)
    size = len(menus)
    report = {
        "scope": "pre-unlock precision simulation", "design_sha256": digest(DESIGN), "roster_sha256": checksum(menus),
        "development_residuals": provenance, "masked_sites": size, "kinases": len(counts), "sites_by_kinase": counts,
        "effective_groups": size ** 2 / sum(n ** 2 for n in counts.values()),
        "menu_multiplicities": sorted(Counter(tuple(sorted(m)) for m in menus.values()).values(), reverse=True),
        "compound_recurrence": dict(sorted(recurrence.items())),
        "settings": len(scenarios), "panels_per_setting": design["panels_per_setting"],
        "bootstrap_draws_per_panel": design["bootstrap_draws"],
        "coverage_outside_registered_range_settings": bad_coverage,
        "half_width_exceeds_registered_limit_settings_at_margin": bad_width,
        "descriptive_between_kinase_intervals": bool(bad_coverage or bad_width),
        "scenarios": scenarios, "test_responses_decoded": 0, "test_actions_generated": 0,
    }
    with stage(root, "precision", purpose="precision simulation using development residuals and masked test metadata") as (folder, _, tallies):
        save_json(folder / "summary.json", report)
        tallies.update(settings=len(scenarios), masked_sites=size)
    return {k: v for k, v in report.items() if k != "scenarios"}
