"""Run frozen thermal calibrations and score both pulse routes and separate controls."""

import argparse
import csv
from pathlib import Path
import numpy as np
from . import controls, forecast, thermal
from ..records import STATES

PREPARATIONS = ("measured", "pulses")
TIMINGS = (
    ("center", 0.36),
    ("center", 0.54),
    ("center", 0.72),
    ("center", 1.08),
    ("gap", 0.0),
)
GRID = (481, 181)


def write(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def run(out, refine=False):
    out.mkdir(exist_ok=True, parents=True)
    fits = thermal.calibration()
    shifts = thermal.scan_centers()[:, 0]
    anchors = forecast.observations()
    plain = controls.observed()
    summary = []
    points = []
    families = [("shared", 1), ("free", 1), ("free", 0), ("free", -1)]
    if refine:
        families.extend(("free", r) for r in (-0.75, -0.5, -0.25, 0.25, 0.5, 0.75))
    for model, r in families:
        p = fits[model][0]
        for clock, spacing in TIMINGS:
            for mode in ("window", "central", "line"):
                args = (p[:, 0], shifts, r, mode, p[:, 1], spacing, clock, GRID)
                # Independent-control estimates and all target predictions use fixed inputs.
                control = controls.simulate(*args)
                target = forecast.predict(*args)
                for j, prep in enumerate(PREPARATIONS):
                    config = dict(
                        model=model,
                        correlation=r,
                        readout=mode,
                        clock=clock,
                        spacing=spacing,
                        preparation=prep,
                    )
                    err = control[j] - plain
                    gaps = target["A"][j] - target["B"][j]
                    actual = anchors["A"] - anchors["B"]
                    rows = dict(
                        target_gap=gaps[-1],
                        rms_gap=np.mean((gaps - actual) ** 2) ** 0.5,
                        rms_absolute=np.mean(
                            [(target[k][j] - anchors[k]) ** 2 for k in ("A", "B")]
                        )
                        ** 0.5,
                    )
                    for i in range(3):
                        rows[f"control_{i}_mse"] = np.mean(err[i] ** 2)
                    summary.append({**config, **rows})
                    for i, s in enumerate(STATES):
                        points.append(
                            {
                                **config,
                                "state": s,
                                "A": target["A"][j, i],
                                "B": target["B"][j, i],
                            }
                        )
    write(out / "scan.csv", summary)
    write(out / "forecasts.csv", points)
    print("Fixed candidates", len(summary))
    for prep in PREPARATIONS:
        block = [v for v in summary if v["preparation"] == prep]
        for hold in (0, 1, 2):
            best = min(
                block,
                key=lambda v: sum(v[f"control_{i}_mse"] for i in range(3) if i != hold),
            )
            print("reserved input", hold, best)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out", type=Path, default=Path("build/thermal-routes/results")
    )
    parser.add_argument("--refine-correlation", action="store_true")
    args = parser.parse_args()
    run(args.out, args.refine_correlation)
