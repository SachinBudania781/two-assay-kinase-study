"""Executable plumbing check on six invented compounds. Not a fitted study policy."""
import json
from itertools import combinations
from pathlib import Path

FIXTURE = Path(__file__).resolve().parents[1] / "fixtures" / "shortlist.json"


def pair_credit(predicted, observed):
    credit = 0.0
    for i, j in combinations(predicted, 2):
        product = (predicted[i] - predicted[j]) * (observed[i] - observed[j])
        credit += 1 if product > 0 else 0.5 if product == 0 else 0
    return credit


def replay(stage):
    f = json.loads(FIXTURE.read_text())
    wt = f["wild_type"]
    cohort = sorted(wt, key=lambda k: (-wt[k], k))[:6]
    if stage == "cohort":
        return cohort
    offset = sum(f["development_offsets"]) / len(f["development_offsets"])
    prior = {k: wt[k] + offset for k in cohort}
    if stage == "fit":
        return prior
    purchase = sorted(prior, key=lambda k: (-prior[k], k))[:2]
    if stage == "acquire":
        return purchase
    truth = f["scoring_truth"]
    updated = prior | {k: truth[k] for k in purchase}
    scores = dict(prior=pair_credit(prior, truth), updated=pair_credit(updated, truth))
    if scores != f["expected"] or pair_credit({"a": 0, "b": 0}, {"a": 1, "b": 2}) != 0.5:
        raise ValueError("Synthetic answer mismatch")
    if stage == "score":
        return scores
    bars = [f'<text x="2" y="{20+i*25}">{k}</text><rect x="80" y="{7+i*25}" width="{v*10}" height="14"/><text x="238" y="{20+i*25}">{v:g}</text>' for i,(k,v) in enumerate(scores.items())]
    return '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 270 60">' + ''.join(bars) + '</svg>'
