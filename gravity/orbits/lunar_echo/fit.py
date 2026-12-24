"""Calibrate on pre-2019 nights and solve the two light legs on the propagated orbit."""

import argparse
import csv
import json
from collections import Counter
from pathlib import Path

import numpy as np
from astropy.utils import iers
from jplephem.pck import PCK
from jplephem.spk import SPK

from gravity.orbits.mercury.orbit import field_ppn

from . import normal_points as records
from .dynamics import Forcing
from .light_time import Geometry


def fit_step(design, errors, nights):
    counts = Counter(nights)
    w = np.array([1 / np.sqrt(counts[day]) for day in nights])
    # Normalize design columns so the condition number measures directional observability.
    weighted = design * w[:, None]
    scales = np.linalg.norm(weighted, axis=0)
    delta, _, rank, s = np.linalg.lstsq(weighted / scales, -errors * w, rcond=None)
    if rank != design.shape[1]:
        raise ArithmeticError("Unidentified parameter in pre-2019 range fit")
    return delta / scales, float(s[0] / s[-1])


def run(kernel, orientation, out, step, spacing, torque, higher_shapes, differential):
    iers.conf.auto_download = False
    points = records.read()
    ep, pck = SPK.open(kernel), PCK.open(orientation)
    g = Geometry(ep, pck, points)
    historical, days, los = g.predict(g.baseline)
    start, end = np.floor(min(days)) - 1, np.ceil(max(days)) + 1
    force = Forcing(ep, pck, start, end, spacing, higher_shapes)
    beta, gamma = field_ppn()
    if (beta, gamma) != (1, 1):
        raise ValueError(
            "Run a separate GR propagation if the smooth-branch coefficients change"
        )
    if differential:
        force.prepare_reference(float(beta), torque, fixed=differential == "fixed")
    tolerance = 0.0005 if differential else 0.015
    train = np.array([r.utc < records.SPLIT for r in points])
    early = [r for r, use in zip(points, train) if use]
    nights = [r.utc[:10] for r in early]
    obs_early = np.array([float(r.time_s) for r in early])
    early_geom = Geometry(ep, pck, early)
    params = np.r_[force.seed, 0.0]
    history = []
    for i in range(6):
        # A single coordinate- and mass-matched trajectory suffices when both laws have identical coefficients.
        solution = force.integrate(
            params[:6], float(beta), step, torque, variation=(i == 0)
        )

        def trajectory(t, state_at=solution):
            return state_at(t)[:3].T

        if i == 0:
            tangent = solution(days[train])[6:].T.reshape(-1, 6, 6)[:, :3]
            design = np.column_stack(
                (
                    1000 * np.einsum("ni,nij->nj", los[train], tangent),
                    np.ones(len(early)),
                )
            )
        early_times, _, _ = early_geom.predict(trajectory, float(gamma))
        residual = (early_times - obs_early) * records.C / 2 + params[6]
        delta, condition = fit_step(design, residual, nights)
        effect = max(abs(design @ delta))
        history.append(
            {
                "iteration": i,
                "train_rms_m": float(np.sqrt(np.mean(residual**2))),
                "max_training_correction_m": float(effect),
                "condition": condition,
            }
        )
        print(history[-1], flush=True)
        settled = effect < tolerance
        if settled or i == 5:
            break
        params += delta
    modeled, _, _ = g.predict(trajectory, float(gamma))
    modeled += 2 * params[6] / records.C
    out.mkdir(parents=True, exist_ok=True)
    with (out / "times.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["utc", "reflector", "de421_s", "propagated_s"])
        for row, d, m in zip(points, historical, modeled, strict=True):
            writer.writerow([row.utc, row.target, f"{d:.13f}", f"{m:.13f}"])
    metadata = {
        "start_J2000_TDB_day": start,
        "end_J2000_TDB_day": end,
        "step_days": step,
        "forcing_grid_days": spacing,
        "torque": torque,
        "higher_shapes": higher_shapes,
        "differential": differential,
        "fit_tolerance_m": tolerance,
        "fit_settled": bool(settled),
        "initial_km_km_per_day": params[:6].tolist(),
        "seed_correction_km_km_per_day": (params[:6] - force.seed).tolist(),
        "range_bias_m": params[6],
        "iterations": history,
    }
    (out / "fit.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(
        "held-out RMS (m)",
        np.sqrt(
            np.mean(
                (
                    (
                        modeled[~train]
                        - np.array(
                            [float(r.time_s) for r in points if r.utc >= records.SPLIT]
                        )
                    )
                    * records.C
                    / 2
                )
                ** 2
            )
        ),
    )
    ep.close()
    pck.close()
    if not settled:
        raise ArithmeticError(
            f"Archived an unsettled fit. Last projected correction {effect:g} m (target {tolerance:g} m)."
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--kernel", type=Path, required=True)
    p.add_argument("--orientation", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--step", type=float, default=1.0)
    p.add_argument("--spacing", type=float, default=0.5)
    p.add_argument("--no-torque", action="store_true")
    p.add_argument(
        "--higher-shapes", choices=("none", "earth", "moon", "both"), default="none"
    )
    p.add_argument(
        "--differential", nargs="?", const="fixed", choices=("fixed", "adaptive")
    )
    a = p.parse_args()
    run(
        a.kernel,
        a.orientation,
        a.out,
        a.step,
        a.spacing,
        not a.no_torque,
        a.higher_shapes,
        a.differential,
    )
