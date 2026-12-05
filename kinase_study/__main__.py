import argparse
import json
from importlib import import_module
from pathlib import Path
from .fixture import replay


def main():
    parser = argparse.ArgumentParser(description="Two-assay kinase study")
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("cohort", "fit", "acquire", "score", "figures"):
        p = commands.add_parser(name, help="Run this stage on the synthetic fixture")
        p.add_argument("--fixture", action="store_true", required=True)
    for name in ("fetch", "mills", "harvard", "kirhub", "inventory", "references", "reagents", "select",
                 "chemistry", "shortlists", "verify", "features", "baseline", "covariance",
                 "calibrate", "audit_development", "probe_search", "verify_acquisition", "primary_policies",
                 "controls", "secondary_policies", "purchase_pipeline", "pipeline_audit", "precision"):
        p = commands.add_parser(name)
        p.add_argument("root", type=Path, help="Local data directory outside the checkout")
    args = parser.parse_args()
    if hasattr(args, "fixture"):
        result = replay(args.command)
    else:
        root = args.root.resolve()
        repo = Path(__file__).resolve().parents[1]
        if root == repo or repo in root.parents:
            parser.error("Choose a storage directory outside the Git checkout")
        result = import_module("." + args.command, __package__).run(root)
    print(result if isinstance(result, str) else json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
