"""Propagate the alternative ring geometries with the shared MESSENGER protocol."""

import argparse
import csv
import json
from pathlib import Path

from gravity.orbits.mercury import tracking

from . import contacts


def reproduce(kernels, out, step=0.75, spacing=0.25, j2=2.18e-7):
    work = out / "orbit"
    work.mkdir(parents=True, exist_ok=True)
    cycles = {
        "alternating": contacts.ALTERNATING,
        "grouped": contacts.GROUPED,
        "both_gated": contacts.DOUBLE,
        "both_fixed": contacts.FIXED,
    }
    coefficients = {name: float(contacts.ppn(ring)[0]) for name, ring in cycles.items()}
    tracking.run(
        kernels, kernels, work, spacing, step, j2, "de430", True, False, coefficients
    )
    full = json.loads((work / "summary.json").read_text())
    report = {
        k: full[k]
        for k in (
            "split_utc",
            "solar_J2",
            "forcing_spacing_days",
            "integration_step_limit_days",
            "asteroid_count",
        )
    }
    for name in (*cycles, "gr", "de430"):
        report[name] = full[name]
    (out / "mercury_summary.json").write_text(json.dumps(report, indent=2) + "\n")
    with (
        (work / "ranges.csv").open() as source,
        (out / "mercury.csv").open("w", newline="") as output,
    ):
        rows = csv.DictReader(source)
        models = ("both_gated", "both_fixed")
        table = csv.writer(output)
        table.writerow(
            [
                "utc",
                "transmit",
                "receive",
                "split",
                *[
                    c
                    for name in models
                    for c in (
                        name + "_roundtrip_s",
                        name + "_minus_observed_m",
                        name + "_minus_gr_m",
                    )
                ],
            ]
        )
        for r in rows:
            assert (
                r["alternating_roundtrip_s"]
                == r["grouped_roundtrip_s"]
                == r["gr_roundtrip_s"]
            )
            values = []
            for name in models:
                diff = float(r[name + "_minus_observed_m"]) - float(
                    r["gr_minus_observed_m"]
                )
                values.extend(
                    [
                        r[name + "_roundtrip_s"],
                        r[name + "_minus_observed_m"],
                        f"{diff:.6f}",
                    ]
                )
            table.writerow(
                [r[key] for key in ("utc", "transmit", "receive", "split")] + values
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kernels", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--step", type=float, default=0.75)
    parser.add_argument("--spacing", type=float, default=0.25)
    parser.add_argument("--j2", type=float, default=2.18e-7)
    args = parser.parse_args()
    reproduce(args.kernels, args.out, args.step, args.spacing, args.j2)
