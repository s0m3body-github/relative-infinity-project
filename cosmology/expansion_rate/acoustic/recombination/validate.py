"""Reproduce the mesh, transfer precision, window support and calibration checks."""

import argparse
import json
from pathlib import Path

import numpy as np

from . import history, records
from .evolve import Solver, controls


def checks(engine):
    data, cov = records.observations()
    errors = np.sqrt(np.diag(cov))[records.CONTROLS :]
    checked = {}
    for model in (
        "galaxy electron",
        "ordinary electron",
        "WMAP standard",
        "alpha rival",
    ):
        names, p, _ = controls(model)
        normal, folder = engine.model(model, names, p, history=True)
        fine, _ = engine.model(model, names, p, precision=True)
        _, low_resolution, _ = records.transfer(normal["bins"], data, cov)
        _, high_resolution, _ = records.transfer(fine["bins"], data, cov)
        grids = {s: history.reconstruct(folder, s) for s in (1, 2, 4, 8)}
        checked[model] = {
            "max_shift_in_band_errors": float(
                np.max(np.abs(np.subtract(low_resolution, high_resolution)) / errors)
            ),
            "reconstructed": grids[1],
            "full_minus_solver": {
                k: grids[1][k] - normal[k]
                for k in (
                    "z_drag",
                    "z_visibility",
                    "theta100",
                    "sound_drag_Mpc",
                    "sound_visibility_Mpc",
                    "damping_wavelength_Mpc",
                )
            },
            "eight_times_coarser_minus_full": {
                k: grids[8][k] - grids[1][k]
                for k in ("z_drag", "sound_drag_Mpc", "damping_wavelength_Mpc")
            },
        }
    weights = np.abs(engine.windows[:, 1:][:, records.BINS[records.CONTROLS :]])
    support = np.sum(weights[engine.windows[:, 0] <= 1200], axis=0) / np.sum(
        weights, axis=0
    )
    return {
        "runs": checked,
        "max_high_window_absolute_weight_at_or_below_1200": float(max(support)),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(
        json.dumps(checks(Solver(args.binary, args.work)), indent=2) + "\n"
    )
