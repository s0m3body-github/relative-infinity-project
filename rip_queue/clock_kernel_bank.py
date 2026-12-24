"""One causal phase response and one fixed Stanford source position for all instruments."""

import sys
import numpy as np
from scipy.optimize import linprog
from foundations.five_dimensional_model.clock_and_fall.ring import phase, records
from foundations.five_dimensional_model.clock_and_fall.ring.timing import (
    return_phases as trace,
    phase_oscillator as oscillator,
    return_validation as validation,
)
from gravity.tungsten_phase import apparatus, analyse
from .stanford_certificate import potential_table
from .science import evidence, verdict


def best(pulls, ids):
    selected = pulls[ids]
    a = np.vstack((selected, -selected))
    n = pulls.shape[1]
    result = linprog(
        np.r_[np.zeros(n), 1.0],
        A_ub=np.c_[a, -np.ones(len(a))],
        b_ub=np.zeros(len(a)),
        A_eq=[np.r_[np.ones(n), 0.0]],
        b_eq=[1.0],
        method="highs",
    )
    if not result.success:
        raise ArithmeticError(result.message)
    w = result.x[:-1]
    v = pulls @ w
    return dict(
        weights=w.tolist(), maximum_pull=float(max(abs(v[ids]))), pulls=v.tolist()
    )


def study(resolution, placement):
    nt, _, nft, disk = trace.MESHES[resolution]
    dx, dz = {
        "centre": (0, 0),
        "left": (-1, 0),
        "right": (1, 0),
        "above": (0, 1),
        "below": (0, -1),
        "ne": (0.6, 0.8),
        "nw": (-0.6, 0.8),
        "se": (0.6, -0.8),
        "sw": (-0.6, -0.8),
    }[placement]
    potential = potential_table(dx * records.POSITION_SE)
    data = trace.stanford_traces(nt, lambda h: potential(h + dz * records.POSITION_SE))
    rows = records.calibrated_settings()
    keys = [(r["height"], r["channel"]) for r in rows]
    stan = np.array([data[k] for k in keys])
    flo, _ = trace.florence_trace(apparatus.NOMINAL, nft, disk)
    f0, fse = analyse.published_transfer()
    curv, cal = validation.curvature_trace(nft, disk)
    obs = np.array(
        [r["observed"] for r in rows] + [analyse.MEASURED, cal["observed_rad"]]
    )
    se = np.array([r["se"] for r in rows] + [fse, cal["se_rad"]])
    standard = [
        (r["reference"] - r["observed"]) / np.hypot(r["se"], r["reference_position_se"])
        for r in rows
    ] + [
        (f0 - analyse.MEASURED) / fse,
        (cal["published_apparatus_rad"] - obs[-1]) / se[-1],
    ]
    periods = np.geomspace(0.02, 3.2, 33)
    names = [("prompt", 0.0, 0.0)]
    for t in periods:
        names.extend(
            (name, float(t), ratio)
            for name, ratio in [
                ("delay", 0.0),
                ("relax", 0.0),
                ("osc", 0.025),
                ("osc", 0.1),
                ("osc", 0.25),
            ]
        )

    def weights(n, dt, name, t, r):
        if name == "prompt":
            return np.ones(n)
        if name == "osc":
            return oscillator.oscillating_weights(n, dt, r, t)
        rem = np.arange(n - 1, -1, -1) * dt
        if name == "delay":
            return np.clip((rem + dt - t) / dt, 0, 1)
        return 1 - np.exp(-rem / t) * (-np.expm1(-dt / t)) * t / dt

    def bank(prefix, dt):
        return np.diff(prefix, axis=-1) @ np.column_stack(
            [weights(prefix.shape[-1] - 1, dt, *m) for m in names]
        )

    y = np.vstack(
        (
            bank(stan, phase.T / nt),
            0.000007
            + (f0 - 0.000007)
            * bank(flo, apparatus.NOMINAL.pulse_spacing / nft)
            / flo[-1],
            bank(curv, cal["pulse_spacing_s"] / nft),
        )
    )
    pulls = (y - obs[:, None]) / se[:, None]
    train = [keys.index((trace.HEIGHT, "upper")), len(rows)]
    keep = sorted(
        set(
            train
            + [i for i, v in enumerate(standard) if abs(v) <= 2]
            + [
                len(rows) + 1,
                keys.index((0.089483193, "upper")),
                keys.index((-0.002758772, "wide")),
            ]
        )
    )
    allfit = best(pulls, keep)
    fit = best(pulls, train)
    bound = (
        np.array(
            [
                (
                    validation.finite_gain(2 * cal["pulse_spacing_s"], t, r, 1.0)
                    if name == "osc"
                    else 1.0
                )
                for name, t, r in names
            ]
        )
        * cal["prefix_error_rad"]
    )
    return dict(
        resolution=resolution,
        placement=placement,
        position_m=[dx * records.POSITION_SE, dz * records.POSITION_SE],
        modes=names,
        rows=keys + ["Florence two-cloud", "Florence three-cloud"],
        observed=obs.tolist(),
        errors=se.tolist(),
        published_pulls=standard,
        vertex_predictions=y.tolist(),
        curvature_error_per_mode_rad=bound.tolist(),
        training=train,
        scored=keep,
        training_fit=fit,
        joint_compatibility=allfit,
        curvature_error_at_joint_rad=float(bound @ allfit["weights"]),
    )


if __name__ == "__main__":
    evidence("common-kernel", study(*sys.argv[1:]))
    verdict("diagnostic")
