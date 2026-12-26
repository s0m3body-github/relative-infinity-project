"""Inspect the research catalogue, check provenance or replay portable decisions."""
import argparse
import json

from .catalogue import load
from .policy import lint


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    commands.add_parser("lint", help="static checks, no solver imports")
    commands.add_parser("list", help="assumptions, protocols, evidence and downstream uses")
    commands.add_parser("cases", help="archived measurements and explicit mechanism links").add_argument(
        "case", nargs="?")
    register = commands.add_parser("register", help="run named providers on the historical register")
    register.add_argument("preparation", choices=["ideal", "stage-survival"])
    register.add_argument("--case", help="run just this measurement and print its signed report")
    commands.add_parser("verify", help="portable replays and archive checks").add_argument(
        "experiments", nargs="*", help="versioned IDs, defaults to all")
    commands.add_parser("plan", help="impact report for changed files or assumptions").add_argument(
        "changes", nargs="+")
    args = parser.parse_args()
    catalogue = load(verify=args.action != "plan")
    if args.action == "lint":
        data = lint(catalogue)
    elif args.action == "list":
        data = dict(assumptions=catalogue.assumptions,
                    experiments=[s.describe() for s in catalogue.studies.values()])
    elif args.action == "cases":
        from .validation import register_index
        data = register_index()
        if args.case:
            if args.case not in data:
                parser.error(f"Unknown registered case {args.case}")
            data = data[args.case]
    elif args.action == "register":
        from .validation import replay_register
        data = replay_register(args.preparation, args.case)
    elif args.action == "plan":
        from .index import plan
        data = plan(catalogue, args.changes)
    else:
        from .experiments import replay
        unknown = set(args.experiments) - catalogue.studies.keys()
        if unknown:
            parser.error(f"Unknown experiment IDs {sorted(unknown)}")
        data = [replay(catalogue, k) for k in args.experiments or catalogue.studies]
    print(json.dumps(data, indent=2, allow_nan=False, sort_keys=True))


if __name__ == "__main__":
    main()
