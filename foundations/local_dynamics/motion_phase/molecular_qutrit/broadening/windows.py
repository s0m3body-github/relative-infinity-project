"""Use the 24 unrefocused controls to profile correlation for both finite windows."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json
from pathlib import Path
import numpy as np
from .profile import profile_minimum
from . import controls, forecast, line
from .study import GRID, TIMINGS, PREPARATIONS, write
from ..uncertainty import native_population


def fit(setting):
    mode, clock, spacing = setting
    snapshot = json.loads(line.CALIBRATION.read_text())
    widths = snapshot["free"]["width_MHz"]
    centers = snapshot["scan_offset_MHz"]
    origin = snapshot["free"]["origin_us"]
    plain = controls.observed()

    @lru_cache(maxsize=256)
    def losses(r):
        prediction = controls.simulate(
            widths, centers, r, mode, origin, spacing, clock, GRID
        )
        return ((prediction - plain) ** 2).mean(axis=(1, 2))

    grid = np.linspace(-1, 1, 25)
    samples = np.array([losses(r) for r in grid])
    fits = []
    for i, prep in enumerate(PREPARATIONS):

        def loss(r):
            return losses(r)[i]

        mse, r = profile_minimum(grid, samples[:, i], loss)
        result = forecast.predict(
            widths, centers, r, mode, origin, spacing, clock, GRID
        )
        a, b = result["A"][i], result["B"][i]
        fits.append(
            dict(
                readout=mode,
                clock=clock,
                spacing=spacing,
                prep=prep,
                r=r,
                control_rms=np.sqrt(mse),
                A=a[-1],
                B=b[-1],
                gap=a[-1] - b[-1],
            )
        )
    return fits


def selected_forecasts(rows):
    p = json.loads(line.CALIBRATION.read_text())
    refs = line.calibrated()
    scores = []
    for mode in ("window", "central"):
        for i, prep in enumerate(PREPARATIONS):
            best = min(
                (row for row in rows if row["readout"] == mode and row["prep"] == prep),
                key=lambda row: float(row["control_rms"]),
            )
            args = (
                p["free"]["width_MHz"],
                p["scan_offset_MHz"],
                float(best["r"]),
                mode,
                p["free"]["origin_us"],
                float(best["spacing"]),
                best["clock"],
            )
            y = forecast.predict(*args, GRID)
            refined = forecast.predict(*args, (601, 241))
            for k, s in enumerate(line.STATES):
                a, b = y["A"][i, k], y["B"][i, k]
                obs_a, obs_b, band = native_population(refs, s)
                obs = float(obs_a - obs_b)
                err = max(abs(y[v][i, k] - refined[v][i, k]) for v in ("A", "B"))
                scores.append(
                    dict(
                        readout=mode,
                        prep=prep,
                        state=s,
                        clock=best["clock"],
                        spacing=best["spacing"],
                        r=best["r"],
                        control_rms=best["control_rms"],
                        observed_A=float(obs_a),
                        observed_B=float(obs_b),
                        A=a,
                        B=b,
                        measured_gap=obs,
                        predicted_gap=a - b,
                        repeat_band=float(band),
                        residual=a - b - obs,
                        ideal_residual=-obs,
                        minus_ideal=a - b,
                        max_refinement=err,
                    )
                )
    return scores


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("build/thermal-routes/results"))
    p.add_argument("--workers", type=int, default=4)
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    settings = [
        (mode, clock, spacing)
        for mode in ("window", "central")
        for clock, spacing in TIMINGS
    ]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = [r for pair in pool.map(fit, settings) for r in pair]
    write(args.out / "window_profile.csv", rows)
    write(args.out / "window_forecasts.csv", selected_forecasts(rows))
    for mode in ("window", "central"):
        for prep in PREPARATIONS:
            print(
                min(
                    (r for r in rows if r["readout"] == mode and r["prep"] == prep),
                    key=lambda r: r["control_rms"],
                )
            )
