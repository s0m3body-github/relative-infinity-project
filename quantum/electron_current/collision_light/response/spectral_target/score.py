"""Replay the released detector calculations using only the Python standard library."""

import argparse
import json

from . import CASES, measurements


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true", help="include each measured point and both predictions")
    args = parser.parse_args()
    reports = [measurements.registered(case) for case in CASES]
    control = measurements.panel(54.4, True, count=36)
    bounds = measurements.readout.archive(measurements.DATA / "strength-bounds.json")
    setting = next(s for s in bounds["settings"] if s["energy"] == 54.4 and s["angle"] == 100)
    if args.json:
        print(json.dumps(dict(cases=reports, alternative_target=control, strength_bound=setting), indent=2))
        return
    for report in [*reports, control]:
        print(report["case"], report["status"], report["standard"]["status"], sep="  ")
    print("100-degree excitation range, measurement band and optical reference (Bohr²/sr)")
    print(setting["excitation_range"], setting["excitation_window"], setting["reference"])


if __name__ == "__main__":
    main()
