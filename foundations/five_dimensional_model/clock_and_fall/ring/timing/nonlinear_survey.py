"""Finite two-dimensional search of the common Stanford apex time and rear-bisector position."""

from functools import lru_cache

import numpy as np
from scipy.optimize import minimize

from .. import phase, records
from . import sensitivity, trajectories

STRIPS = 8


def investigate(strip):
    if not 0 <= strip < STRIPS:
        raise ValueError("Invalid apex-time interval")
    rows = [r for r in records.calibrated_settings() if r["channel"] != "beyond"]
    heights = sorted({r["height"] for r in rows})
    left = trajectories.offset_for_clearance(0.075, phase.INNER)

    # With a symmetric splitter and mirror, reversing both time and apex delay gives identical phases.
    def geometry(u, v):
        return left * (1 - u), phase.T * (strip + v) / STRIPS

    def evaluate(x, apex, panels, angular_panels=8):
        by_height = {
            h: sensitivity.prediction(
                h, x, apex - phase.APEX_DELAY, panels, angular_panels
            )
            for h in heights
        }
        return np.array([by_height[r["height"]][r["channel"]] for r in rows])

    measured = np.array([r["observed"] for r in rows])
    errors = np.array([r["se"] for r in rows])

    @lru_cache(maxsize=1024)
    def pulls(u, v):
        return (evaluate(*geometry(u, v), 40) - measured) / errors

    grid = [
        (float(u), float(v)) for u in np.linspace(0, 1, 9) for v in np.linspace(0, 1, 9)
    ]
    upper = np.array([r["height"] > 0.04 and r["channel"] == "upper" for r in rows])
    masks = {
        "two_upper": upper,
        "two_upper_and_six_wide": upper | [r["channel"] == "wide" for r in rows],
        "all_18": np.ones(len(rows), dtype=bool),
    }
    out = {}
    for label, mask in masks.items():

        def loss(uv):
            return float(max(abs(pulls(*uv)[mask])))

        best = min(grid, key=loss)
        start = np.array(best)
        # A nondegenerate simplex at corners of the search strip.
        signs = np.where(start < 0.5, 1, -1)
        simplex = np.vstack((start, start + np.diag(0.06 * signs)))
        opt = minimize(
            loss,
            start,
            method="Nelder-Mead",
            bounds=[(0, 1)] * 2,
            options=dict(initial_simplex=simplex, xatol=2e-6, fatol=1e-6, maxiter=150),
        )
        best = min((best, opt.x), key=loss)
        x, t = geometry(*best)
        coarse, fine = evaluate(x, t, 160), evaluate(x, t, 320, 16)
        z = (fine - measured) / errors
        out[label] = dict(
            x_mm=float(x * 1000),
            apex_delay_ms=float(t * 1000),
            shift_from_archived_ms=float((t - phase.APEX_DELAY) * 1000),
            worst_statistical_pull=float(max(abs(z[mask]))),
            mesh_sensitivity_rad=float(max(abs(coarse - fine))),
            all_signed_pulls=z.tolist(),
            all_phases_rad=fine.tolist(),
            grid_points=len(grid),
            optimizer_evaluations=opt.nfev,
        )
    return dict(
        apex_interval_s=[phase.T * strip / STRIPS, phase.T * (strip + 1) / STRIPS],
        transverse_interval_m=[left, 0],
        nominal_apex_s=phase.APEX_DELAY,
        settings=[
            dict(
                height_m=r["height"],
                channel=r["channel"],
                observed=r["observed"],
                statistical_se=r["se"],
                published_band=r["trace"],
            )
            for r in rows
        ],
        witnesses=out,
    )
