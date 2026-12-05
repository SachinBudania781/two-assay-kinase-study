"""Run simple control policies and the binary informer comparator on development."""

from itertools import combinations
import json
from math import fsum
from pathlib import Path

import numpy as np

from .calibrate import quartile_queries
from .covariance import prior
from .informer import activity, fit_binary_profiles, informer_search, posterior_activity, site_profiles
from .model_data import observation_key
from .primary_policies import (
    Action,
    covariance,
    describe,
    rank_credit,
    ranking,
    rehearsal,
    replay_action,
    winner,
)
from .probe_search import lexical_maximum, score_queries, search_screen
from .storage import digest, save_json, stage

EXAMPLE = Path(__file__).resolve().parents[1] / "fixtures" / "boise-pkis1-example.json"


def b_leaders(case):
    # Leaders are the compounds already nominated as candidates for final ranking.
    return tuple(sorted(case.targets, key=lambda i: (-case.model.mean[i], case.ids[i]))[:2])


def diverse_pair(menu, ids, chemistry):
    pairs = np.array(list(combinations(sorted(menu, key=lambda i: ids[i]), 2)), dtype=int)
    chosen, _ = lexical_maximum(1.0 - chemistry[pairs[:, 0], pairs[:, 1]])
    return tuple(map(int, pairs[chosen]))


def control_action(model, case, screen, cells, responses):
    _, credit = score_queries(model.mean, covariance(model), case.targets, np.array([cells]))
    action = Action(screen, cells, float(credit[0]))
    return describe(action, case.rows) | {
        "development_observed_credit": replay_action(model, case.rows, case.targets, action, responses)
    }


def public_example():
    data = json.loads(EXAMPLE.read_bytes())
    profiles = fit_binary_profiles(data["training"])
    ids = data["compounds"]
    targets = list(range(len(ids)))
    q, u, n = informer_search(profiles, targets, targets, ids)
    scores = posterior_activity(profiles, q, targets, [data["held_out"][i] for i in q])
    if list(q) != data["reference_pair"]:
        raise AssertionError("PKIS1 reference pair changed")
    if not np.isclose(u, data["reference_expected_hits"], rtol=0, atol=1e-12):
        raise AssertionError("PKIS1 reference expected hits changed")
    np.testing.assert_allclose(scores, data["reference_posterior"], rtol=0, atol=1e-12)
    return dict(
        source=data["source"],
        source_sha256=data["source_sha256"],
        training_profiles=len(profiles),
        candidate_pairs=n,
        selected_pair=[ids[i] for i in q],
        expected_top2_active_hits=u,
        posterior_matches_reference=True,
    )


def evaluate_controls(case, cases, responses, rho, eta):
    base = case.model
    rows, t, ids = case.rows, case.targets, case.ids
    observed = [responses[observation_key(rows[i])] for i in t]
    records = {}
    for name, values in (("zero_wt", [rows[i]["wt"] for i in t]), ("zero_fitted", base.mean[t])):
        records[name] = dict(
            readings=0,
            ranking=ranking(values, rows, t),
            development_observed_credit=rank_credit(values, observed),
        )
    records["two_b_leaders"] = control_action(base, case, "B", b_leaders(case), responses)
    rank_model = prior(
        rows, base.mean, case.fit["residual_sd"], rho, eta, branches=case.branches, rank_only=True
    )
    for p, menu in case.menus.items():
        search = search_screen(base.mean, covariance(base), ids, t, menu)
        if p == "A":
            opt = winner("A", search)
            records["forced_a"] = describe(opt, rows) | {
                "development_observed_credit": replay_action(base, rows, t, opt, responses)
            }
        records[f"quartile_{p}"] = control_action(base, case, p, quartile_queries(rows, p), responses)
        records[f"diverse_{p}"] = control_action(
            base, case, p, diverse_pair(menu, ids, case.branches[0]), responses
        )
        # Enumerate all uniformly weighted actions. Each is updated and graded separately.
        n = len(search.queries)
        realized = (
            fsum(replay_action(base, rows, t, Action(p, tuple(q), 0.0), responses) for q in search.queries)
            / n
        )
        records[f"uniform_{p}"] = dict(
            readings_per_action=2,
            actions=n,
            probability_per_action=1 / n,
            mean_expected_credit=float(search.utilities.mean()),
            mean_development_observed_credit=realized,
        )
        ranked = search_screen(rank_model.mean, covariance(rank_model), ids, t, menu)
        rank_action = winner(p, ranked)
        records[f"rank_kernel_{p}"] = describe(rank_action, rows) | {
            "development_observed_credit": replay_action(rank_model, rows, t, rank_action, responses)
        }
    b = case.menus["B"]
    b_targets = [b.index(i) for i in t]
    b_ids = [ids[i] for i in b]
    profiles = site_profiles(cases, rows[0]["gene"], b_ids, responses)
    q, u, n = informer_search(profiles, range(len(b)), b_targets, b_ids)
    labels = [activity(responses.get(observation_key(rows[b[i]]))) for i in q]
    posterior = posterior_activity(profiles, q, b_targets, labels)
    records["boise_style"] = dict(
        probes=[b_ids[i] for i in q],
        candidate_pairs=n,
        training_profiles=len(profiles),
        expected_top2_active_hits=u,
        activity_ranking=ranking(posterior, rows, t),
        development_observed_credit=rank_credit(posterior, observed),
    )
    return records


def run(root):
    example = public_example()
    with stage(root, "controls", purpose="comparator development rehearsal") as (folder, _, counts):
        cases, responses, fit, model_sha = rehearsal(root, robustness=False)
        report = {
            site: evaluate_controls(case, cases, responses, fit["rho"], fit["eta"])
            for site, case in cases.items()
        }
        save_json(folder / "controls.json", report)
        counts.update(
            development_sites=len(cases),
            controls_per_site=len(next(iter(report.values()))),
            exact_uniform_actions=sum(
                v[f"uniform_{p}"]["actions"] for v in report.values() for p in ("A", "B")
            ),
        )
        summary = dict(
            counts=dict(counts),
            scope="development rehearsal",
            public_example=example,
            activity_rule="native percent control <= 35",
            b_leaders="six B targets",
            model_sha256=model_sha,
            details_sha256=digest(folder / "controls.json"),
            test_actions_generated=0,
            test_responses_decoded=0,
        )
        save_json(folder / "summary.json", summary)
    return summary
