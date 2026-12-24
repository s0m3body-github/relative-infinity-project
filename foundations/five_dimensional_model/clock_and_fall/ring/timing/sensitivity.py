"""Shared transverse survey and apex timing sensitivities for the nine Stanford runs."""

from functools import cache
from math import hypot

import numpy as np
from scipy.optimize import linprog

from .. import phase, records
from . import population, trajectories


@cache
def prediction(height, x, delay_shift, panels, angular_panels=8):
    """Both clouds see one potential. Integrate exactly through the sector thickness."""
    nodes = [
        (hypot(r * np.cos(a) - x, r * np.sin(a)), r * wr * wa)
        for r, wr in phase.gauss4(phase.INNER, phase.OUTER, 1)
        for a, wa in phase.gauss4(
            -trajectories.ANGLE, trajectories.ANGLE, angular_panels
        )
    ]
    b, weights = np.array(nodes).T
    weights /= trajectories.ANGLE * (phase.OUTER**2 - phase.INNER**2) * phase.HEIGHT

    def potential(z):
        zg = z[:, None]
        return (
            np.arcsinh((zg + phase.HEIGHT / 2) / b)
            - np.arcsinh((zg - phase.HEIGHT / 2) / b)
        ) @ weights

    weights_t, split, centre, baseline = np.array(
        list(phase.time_samples(height, panels, delay=phase.APEX_DELAY + delay_shift))
    ).T
    result = []
    for c, s, factor in (
        (centre, split, 1),
        (centre + split, split / 13, 13),
        (centre - split, split / 13, 13),
    ):
        a, bpos = c + s, c - s
        contrast = (potential(a) - potential(bpos)) - (
            potential(a - baseline) - potential(bpos - baseline)
        )
        result.append(
            float(
                -factor
                * phase.RECOIL_MASS
                * phase.G
                * phase.MASS
                / phase.HBAR
                * (weights_t @ contrast)
            )
        )
    return records.channels(result)


def analyse():
    channels = ("wide", "upper", "lower")
    readings = [r for r in records.calibrated_settings() if r["channel"] in channels]
    jac, sensitivity_error = [], []
    for r in readings:
        h, key = r["height"], r["channel"]
        if abs(prediction(h, 0, 0, 120)[key] - r["local"]) > 2e-6:
            raise ArithmeticError("The nominal sector and the original phase disagree")

        def slopes(step):
            def value(x, t):
                return prediction(h, x, t, 120)[key]

            # Units of phase per mm of displacement and per ms of apex delay.
            return np.array(
                [value(step, 0) - value(-step, 0), value(0, step) - value(0, -step)]
            ) * (0.001 / (2 * step))

        coarse, fine = slopes(0.001), slopes(0.0005)
        jac.append(fine)
        sensitivity_error.append(abs(coarse - fine).tolist())
    jac = np.array(jac)
    se = np.array([r["se"] for r in readings])
    pulls = np.array([r["local"] - r["observed"] for r in readings]) / se
    design = jac / se[:, None]
    left = trajectories.offset_for_clearance(0.075, phase.INNER) * 1000
    bounds = [
        (left, 0),
        ((-phase.T - phase.APEX_DELAY) * 1000, (phase.T - phase.APEX_DELAY) * 1000),
    ]
    adverse = np.array(
        [r["channel"] == "upper" and r["height"] > 0.04 for r in readings]
    )
    if sum(adverse) != 2:
        raise ValueError("Both adverse upper phases are required")
    designs = {}
    for name, mask in (
        ("upper_pair", adverse),
        (
            "upper_pair_and_wide",
            adverse | np.array([r["channel"] == "wide" for r in readings]),
        ),
        ("all_18", np.ones(len(readings), dtype=bool)),
    ):
        d, z = design[mask], pulls[mask]
        inequalities = np.vstack((d, -d))
        target = np.r_[-z, z]
        plan = linprog(
            [0, 0, 1],
            A_ub=np.column_stack((inequalities, -np.ones(len(target)))),
            b_ub=target,
            bounds=bounds + [(0, None)],
        )
        if not plan.success:
            raise ArithmeticError(plan.message)
        x, t, worst = map(float, plan.x)
        # Intersect the two-error strips and project onto the apex-time axis.
        window = []
        for sign in (1, -1):
            bound = linprog(
                [0, sign], A_ub=inequalities, b_ub=target + 2, bounds=bounds
            )
            if bound.success:
                window.append(float(bound.x[1]))
            elif bound.status != 2:
                raise ArithmeticError(bound.message)
        checked = []
        for r in readings:
            h, k = r["height"], r["channel"]
            coarse, fine = [
                prediction(h, x / 1000, t / 1000, panels)[k] for panels in (120, 240)
            ]
            checked.append(
                dict(
                    height_m=h,
                    channel=k,
                    phase_rad=fine,
                    observed_rad=r["observed"],
                    statistical_se_rad=r["se"],
                    published_band_rad=r["trace"],
                    residual_rad=fine - r["observed"],
                    reference_residual_rad=r["reference"] - r["observed"],
                    statistical_pull=(fine - r["observed"]) / r["se"],
                    grid_change_rad=fine - coarse,
                )
            )
        designs[name] = dict(
            linear_worst_pull=worst,
            shared_x_mm=x,
            shared_apex_shift_ms=t,
            linear_two_error_timing_window_ms=window,
            exact_geometry_worst_pull_at_linear_solution=max(
                abs(r["statistical_pull"])
                for r, included in zip(checked, mask, strict=True)
                if included
            ),
            nonlinear_readings=checked,
        )
    singular = np.linalg.svd(design, compute_uv=False)
    pop = population.report()
    return dict(
        column_units=["mm", "ms"],
        shared_x_interval_mm=[left, 0],
        surveyed_baseline_m=0.24,
        signed_phase_jacobian=jac.tolist(),
        slope_step_changes=sensitivity_error,
        standardized_singular_values=singular.tolist(),
        settings=[[r["height"], r["channel"]] for r in readings],
        designs=designs,
        original_nine_runs=[r._asdict() for r in phase.readings()],
        per_run_subtracted_and_pooled=phase.reductions(phase.readings()),
        balanced_population=pop["comparison"],
        population_covariance_rad2=pop["covariance_rad2"],
    )
