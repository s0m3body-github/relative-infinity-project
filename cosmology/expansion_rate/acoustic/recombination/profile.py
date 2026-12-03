"""Nonlinear stress test of the forecast covariance using new transfer solutions."""

import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares

from . import records
from .evolve import Solver, controls


def profile(engine, model, pool, enforce_ruler=False):
    names, mean, cov = controls(model)
    root = np.linalg.cholesky(cov)
    if model == "ordinary electron":
        conditional_ruler_error = root[names.index("hrd"), names.index("hrd")]
        root = np.delete(root, names.index("hrd"), axis=1)
    data, measurement = records.observations()
    n = root.shape[1]

    @lru_cache(maxsize=256)
    def evaluate(point):
        x = np.asarray(point)
        p = mean + root @ x
        curve, _ = engine.model(model, names, p)
        _, predicted, covariance = records.transfer(curve["bins"], data, measurement)
        diff = np.asarray(predicted) - data[records.CONTROLS :]
        noise = solve_triangular(np.linalg.cholesky(covariance), diff, lower=True)
        penalty = list(x)
        if enforce_ruler:
            if model != "ordinary electron":
                raise ValueError(
                    "The varying-material trials already enforce the galaxy ruler."
                )
            actual_hrd = p[names.index("H0")] * curve["sound_drag_Mpc"] / 100
            penalty.append(
                (actual_hrd - p[names.index("hrd")]) / conditional_ruler_error
            )
        return curve, np.r_[noise, penalty]

    def residual(x):
        return evaluate(tuple(x))[1]

    def jac(x):
        step = 0.08
        # A finite fraction of the prior width stays above transfer-solver interpolation noise.
        directions = np.eye(n) * step
        curves = list(pool.map(residual, x + directions))
        return (np.asarray(curves) - residual(x)).T / step

    start = np.zeros(n)
    if model == "ordinary electron":
        # Start near the known acoustic phase mismatch, then use the measured high bands.
        def angle(offset):
            p = dict(zip(names, mean + root @ offset, strict=True))
            return engine.run(p, 1.0)[0]["theta100"]

        gradient = np.array([(angle(col) - angle(-col)) / 2 for col in np.eye(n)])
        start = (1.041 - angle(start)) * gradient / (gradient @ gradient)
    opt = least_squares(residual, start, jac=jac, max_nfev=26, xtol=2e-3, ftol=2e-4)
    curve, joint = evaluate(tuple(opt.x))
    count = len(data) - records.CONTROLS
    result = {
        "converged": bool(opt.success),
        "evaluations": int(opt.nfev),
        "survey_chi_squared": float(joint[:count] @ joint[:count]),
        "external_penalty": float(joint[count:] @ joint[count:]),
        "total": float(joint @ joint),
        "parameters": dict(zip(names, mean + root @ opt.x, strict=True)),
        "q": curve["q"],
        "alpha_ratio": curve["alpha_ratio"],
        "theta100": curve["theta100"],
        "implied_hrd_Mpc": float(
            curve["sound_drag_Mpc"] * (mean + root @ opt.x)[names.index("H0")] / 100
        ),
    }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("models", nargs="+")
    args = parser.parse_args()
    solver = Solver(args.binary, args.work, threads=2)
    results = {}
    with ThreadPoolExecutor(max_workers=5) as pool:
        for model in args.models:
            joint = model == "ordinary with galaxy ruler"
            results[model] = profile(
                solver, "ordinary electron" if joint else model, pool, joint
            )
            args.output.write_text(json.dumps(results, indent=2) + "\n")
            print(model, results[model]["total"], flush=True)
