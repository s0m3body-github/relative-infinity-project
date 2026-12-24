"""Combine independent orbit-fit outputs once, preserving one original measurement archive."""

import argparse
import csv
import json
from pathlib import Path

from .normal_points import read

RUNS = {
    "quadrupole_s": "nominal",
    "quadrupole_refined_s": "fine",
    "no_torque_s": "no-torque",
    "earth_shape_s": "earth-only",
    "moon_shape_s": "moon-only",
    "degree4_coarse_s": "higher",
    "degree4_medium_s": "higher-fine",
    "degree4_s": "higher-quarter",
    "degree4_fixed_half_s": "fixed",
    "degree4_fixed_quarter_s": "fixed-fine",
}


def assemble(directory, out, checks=False):
    out.mkdir(parents=True, exist_ok=True)
    records = [{"utc": r.utc, "reflector": str(r.target)} for r in read()]
    fits = {}
    for key, name in RUNS.items():
        path = directory / name
        with (path / "times.csv").open() as stream:
            for dest, row in zip(records, csv.DictReader(stream), strict=True):
                if (dest["utc"], dest["reflector"]) != (row["utc"], row["reflector"]):
                    raise ValueError("Mismatched station transmit epoch or target")
                if dest.setdefault("de421_s", row["de421_s"]) != row["de421_s"]:
                    raise ValueError("Ephemeris control changed between fits")
                dest[key] = row["propagated_s"]
        metadata = json.loads((path / "fit.json").read_text())
        metadata.setdefault("higher_shapes", "none")
        if isinstance(metadata["higher_shapes"], bool):
            metadata["higher_shapes"] = "both" if metadata["higher_shapes"] else "none"
        metadata.setdefault("differential", None)
        metadata.setdefault("fit_tolerance_m", 0.015)
        last = metadata["iterations"][-1]
        metadata.setdefault(
            "fit_settled",
            last["max_training_correction_m"] < metadata["fit_tolerance_m"],
        )
        if not metadata["fit_settled"]:
            raise ValueError(f"{name} has not settled at its declared fit tolerance")
        fits[key] = metadata
    with (out / "forecast.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(records[0]), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(records)
    (out / "calibrations.json").write_text(json.dumps(fits, indent=2) + "\n")

    if checks:
        comparisons = {}
        for name in ("direct", "half", "quarter"):
            item = json.loads((directory / f"same-state-{name}.json").read_text())
            item.setdefault("method", "fixed deviation")
            comparisons[name] = item
        (out / "numerical_checks.json").write_text(
            json.dumps(comparisons, indent=2) + "\n"
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument(
        "--checks",
        action="store_true",
        help="Include the three same-state numerical replays",
    )
    args = p.parse_args()
    assemble(args.directory, args.out, args.checks)
