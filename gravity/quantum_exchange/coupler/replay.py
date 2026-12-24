"""Export all measured residuals once, with the alternate preparation identified."""

import csv
import json
from pathlib import Path

from simulator.evidence import evaluate


# Freeze the cohort of the published capacitor study as the live suite grows.
COUPLER_CASES = (
    "swap-revival",
    "transferred-phase",
    "two-photon-yield",
    "raised-clock",
    "photon-number-timing",
    "neutron-rabi-2012",
    "neutron-spectrum-2018",
    "neutron-ramsey-2021",
    "capture-mass-energy",
    "tungsten-source-phase",
    "drive-field-energy",
    "drive-power-traces",
)


def replay(directory, before=None):
    rows = []
    snapshots = {}
    for preparation in ("ideal", "stage-survival"):
        cases = [evaluate(preparation, case=name)[0] for name in COUPLER_CASES]
        if before is not None:
            baseline = json.loads((before / f"before-{preparation}.json").read_text())
            if json.loads(json.dumps(cases)) != baseline:
                raise ValueError(f"{preparation} differs from the baseline")
        for case in cases:
            if preparation != "ideal" and case["case"] != "two-photon-yield":
                if case != snapshots[case["case"]]:
                    raise ValueError(f"{preparation} changed {case['case']}")
                continue
            snapshots[case["case"]] = case
            for point in case["comparison"]["points"]:
                rows.append(
                    dict(
                        case=case["case"],
                        preparation=preparation,
                        hajduch_status=case["status"],
                        standard_status=case["standard"]["status"],
                        standard_theory=case["standard"]["family"],
                        unit=case["comparison"]["unit"],
                        source=case["source"],
                        **point,
                    )
                )
    with (directory / "measured_residuals.csv").open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare-before", type=Path)
    args = parser.parse_args()
    replay(Path(__file__).parent, args.compare_before)
