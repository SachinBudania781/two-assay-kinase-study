"""Measure and verify the masked acquisition workload for each registered model branch."""

import argparse
import json
import math
import platform
from pathlib import Path
from time import perf_counter
import tracemalloc

from .locked_choices import make_case
from .primary_policies import primary
from .purchase_pipeline import cell
from .test_reveal import load_commitment
from .test_sensitivities import BRANCHES, CORE


def profile(masked, locked):
    results = {}
    for branch in BRANCHES:
        tracemalloc.start()
        start = perf_counter()
        pairs = 0
        try:
            for s, spec in masked["sites"].items():
                fit = masked["primary"]
                if branch == "gene_disjoint":
                    fit = masked["disjoint"]
                elif branch == "scaffold_held_out":
                    fit = masked["scaffold_models"][spec["scaffold_model"]]
                label = (
                    "full"
                    if branch in ("main", "catalog", "gene_disjoint", "scaffold_held_out")
                    else branch
                )
                case = make_case(spec, fit, label)
                targets = spec["catalog"] if branch == "catalog" else case.targets
                a, b, g, _, _, _ = primary(case.model, case.refits, targets, case.menus, case.ids)
                pairs += sum(math.comb(len(q), 2) for q in case.menus.values())
                for key, selected in zip(CORE, (b, g, a)):
                    plan = locked["policies"][branch + "/" + key][s]
                    if [cell(case.rows[i]) for i in selected.cells] != plan["purchases"]:
                        raise ValueError(f"{s} {branch}/{key} no longer reproduces the commitment")
                    if not math.isclose(
                        selected.utility, plan["expected_credit"], rel_tol=0, abs_tol=1e-10
                    ):
                        raise ValueError(
                            f"{s} {branch}/{key} utility no longer reproduces the commitment"
                        )
            elapsed = perf_counter() - start
            _, peak = tracemalloc.get_traced_memory()
        finally:
            tracemalloc.stop()
        results[branch] = dict(
            sites=len(masked["sites"]),
            evaluated_same_screen_pairs=pairs,
            wall_seconds=round(elapsed, 4),
            peak_traced_bytes=peak,
        )
    return dict(
        workload="Build the prior and its refits, search same-screen pairs and verify committed choices.",
        timing="One sequential masked replay per branch, including memory instrumentation.",
        memory_measure="Peak bytes tracked by tracemalloc for the branch, excluding full process RSS.",
        environment=dict(
            python=platform.python_version(), system=platform.system(), machine=platform.machine()
        ),
        branches=results,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("inputs", "actions", "output"):
        parser.add_argument(field, type=Path)
    args = parser.parse_args()
    data = profile(*load_commitment(args.inputs, args.actions))
    with args.output.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(data, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write("\n")
    print(
        f"Verified the committed choices and utilities for {len(data['branches'])} model branches."
    )
