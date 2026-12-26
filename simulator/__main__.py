"""Run one local exchange, or replay all published-measurement fixtures."""

import sys

if __name__ == "__main__" and sys.argv[1:2] in (["check"], ["parity"]):
    from .job_budget import enter
    enter()

import argparse
import json
from pathlib import Path

from gravity.static_fields.finite_gravity import rational
from quantum.electron_current.hajduch_electron_current import ONE, norm

from .evidence import evaluate
from .hoi import CASES as MICROWAVE
from .lab.providers import routes
from .local import ZERO, exchange


def display(value):
    return "unresolved" if value is None else f"{value:.8g}"


def print_table(reports, preparation):
    print(
        f"Preparation: {preparation}. Percentages use the RMS of the measured values as their denominator.\n"
    )
    print(
        "| Test | Points | Hajduch error | Standard error | Standard theory | Model difference | Hajduch / standard |"
    )
    print("| --- | ---: | ---: | ---: | --- | ---: | --- |")

    def pct(value):
        if value is None:
            return "n/a"
        if 0 < value < 0.000001:
            return "<0.000001%"
        if 0 < value < 0.01:
            return f"{value:.3g}%"
        return f"{value:.2f}%"

    for r in reports:
        s, c = r["standard"], r["comparison"]
        print(
            f"| {r['case']} | {len(c['points'])} | {pct(c['hajduch_error_pct'])} | "
            f"{pct(c['standard_error_pct'])} | {s['family']} | {pct(c['model_distance_pct'])} | {r['status']} / {s['status']} |"
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    run = sub.add_parser(
        "exchange", help="start with one excitation at A and evolve one A–B bond"
    )
    run.add_argument(
        "population_cycles",
        type=str,
        help="local count × exchange/reference rate, e.g. 1/4",
    )
    prepared = sub.add_parser(
        "prepared", help="replay the preparation-based cavity and loop studies"
    )
    prepared.add_argument("--out", type=Path, default=Path("build/prepared-exchange"))
    check = sub.add_parser(
        "check", help="score experimental claims; exit 1 on an open gap"
    )
    check.add_argument(
        "--preparation", choices=["ideal", "stage-survival"], default="ideal"
    )
    selection = check.add_mutually_exclusive_group()
    selection.add_argument("--case", choices=(*routes("ideal"), *MICROWAVE),
                           help="run a single measurement fixture")
    selection.add_argument("--include-supplements", action="store_true",
                           help="include the microwave supplement alongside the frozen register")
    output = check.add_mutually_exclusive_group()
    output.add_argument(
        "--table",
        action="store_true",
        help="print a Markdown table of paired percentage errors",
    )
    output.add_argument(
        "--json", action="store_true", help="emit the machine-readable evidence report"
    )
    priority = sub.add_parser("parity", help="check every enrolled reference success and its regression controls")
    priority.add_argument("--preparation", choices=["ideal", "stage-survival"], default="ideal")
    priority.add_argument("--json", action="store_true", help="list every priority target with its verdict")
    args = parser.parse_args()
    if args.command == "parity":
        from .parity import assess

        gate = assess(evaluate(args.preparation), args.preparation)
        if args.json:
            print(json.dumps(gate, indent=2, allow_nan=False))
        else:
            print(f"{gate['reference_passing_cases']} reference-passing cases in {gate['cases']} cases. "
                  f"{gate['open_targets']} unresolved case, component or calibration entries. "
                  f"{gate['merged_targets']} accepted only under a merged interval.")
            for target in gate["targets"]:
                if target["status"] not in ("pass", "replayed"):
                    print("  ".join(filter(None, (target["case"], target["setting"], target["status"]))))
            for case in gate["protocols_to_review"]:
                print(f"{case}  review the measurement protocol")
        return int(gate["numerical_gate"] == "open")
    if args.command == "prepared":
        from foundations.local_dynamics.prepared_exchange.replay import run

        run(args.out)
        return 0
    if args.command == "exchange":
        try:
            cycles = rational(args.population_cycles)
        except (ValueError, ZeroDivisionError) as e:
            parser.error(str(e))
        state = [ONE, ZERO]
        sent = exchange(state, 0, 1, cycles)
        print(
            f"P(A) = {float(norm(state[0])):.9f}   P(B) = {float(norm(state[1])):.9f}"
        )
        print(f"Net A to B = {float(sent):.9f} excitation quanta")
        return 0
    reports = evaluate(args.preparation, args.case)
    if args.include_supplements:
        for case in MICROWAVE:
            reports.extend(evaluate(args.preparation, case))
    if args.json:
        print(
            json.dumps(
                {"preparation": args.preparation, "cases": reports},
                indent=2,
                allow_nan=False,
            )
        )
    elif args.table:
        print_table(reports, args.preparation)
    else:
        for report in reports:
            reference = report["standard"]
            comparison = report["comparison"]
            print(
                f"{report['case']}  |  Hajduch {report['status']}  |  {reference['theory']} {reference['status']}"
            )
            print(
                f"  RMS error ({comparison['unit']}): Hajduch {display(comparison['hajduch_rmse'])}, "
                f"standard {display(comparison['standard_rmse'])}. "
                f"Max |Hajduch − standard| {display(comparison['max_abs_model_difference'])}"
            )
            if len(comparison["points"]) <= 2:
                for p in comparison["points"]:
                    uncertainty = (
                        ""
                        if p["observed_se"] is None
                        else f" ± {display(p['observed_se'])}"
                    )
                    print(
                        f"  {p['setting']}: measured {display(p['observed'])}{uncertainty}, "
                        f"Hajduch {display(p['hajduch'])}, standard {display(p['standard'])}"
                    )
            print(f"  Criterion: {report['criterion']}")
    return int(any(r["status"] != "PASS" for r in reports))


if __name__ == "__main__":
    raise SystemExit(main())
