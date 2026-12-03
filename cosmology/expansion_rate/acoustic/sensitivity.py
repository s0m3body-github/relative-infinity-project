"""Independent quadrature and nonlinear checks, using the released microwave chains."""

import argparse
import json
from math import hypot, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares, minimize_scalar

from . import distances as d
from . import records


def chain_parameters(folder):
    chains = []
    for i in range(1, 9):
        path = folder / f"CLASS.{i}.txt"
        with path.open() as stream:
            names = stream.readline().lstrip("#").split()
        columns = [names.index(name) for name in ("weight", "H0", "Omega_m", "rs_drag")]
        data = np.loadtxt(path, usecols=columns)
        chains.append(data[round(0.30 * len(data)) :])
    combined = np.concatenate(chains)
    weights = combined[:, 0] / combined[:, 0].sum()
    parameters = combined[:, 1:]
    means, covariance = d.calibration()
    np.testing.assert_allclose(weights @ parameters, means, rtol=1e-10)
    np.testing.assert_allclose(
        np.cov(parameters.T, aweights=weights, ddof=0), covariance, rtol=1e-8
    )
    return parameters, weights


def distance_matrix(parameters, rows, radiation=0.0):
    """Direct Gauss–Legendre integration for whole parameter vectors."""
    rate, matter, ruler = parameters.T
    scale = float(d.LIGHT) / (rate * ruler)
    nodes, weights = leggauss(24)

    def radial(redshift):
        ap = 1 + np.atleast_1d(redshift)
        return (1 + matter[:, None] * (ap**3 - 1) + radiation * (ap**4 - 1)) ** -0.5

    response = []
    for z, kind, _ in rows:
        dh = radial(z)[:, 0]
        if kind == "DH":
            response.append(scale * dh)
            continue
        dm = (z / 2) * (radial((z / 2) * (1 + nodes)) @ weights)
        response.append(scale * (dm if kind == "DM" else np.cbrt(z * dm**2 * dh)))
    return np.column_stack(response)


def nonlinear_scores(parameters, weights, rows, cov):
    data = np.array([r.value for r in rows])
    scores = {}
    for model in ("local", "microwave"):
        sample = parameters.copy()
        scale_mean = scale_second_moment = 1.0
        if model == "local":
            sample[:, 0] = d.LOCAL_RATE
            # Positive H0, lognormal with the independently reported mean and variance.
            scale_mean = 1 + (d.LOCAL_ERROR / d.LOCAL_RATE) ** 2
            scale_second_moment = scale_mean**3
        curves = distance_matrix(sample, rows)
        mean = (weights @ curves) * scale_mean
        second = curves.T @ (weights[:, None] * curves) * scale_second_moment
        residual = mean - data
        total = cov + second - np.outer(mean, mean)
        scores[model] = float(residual @ np.linalg.solve(total, residual))
    return scores


def profile_score(rows, data, cov, parameters, parameter_cov, radiation):
    """Gaussian calibration penalty, full nonlinear prediction and Gaussian survey likelihood."""
    root = np.linalg.cholesky(parameter_cov)
    obs_root = np.linalg.cholesky(cov)

    def residual(offset):
        p = parameters + root @ offset
        diff = distance_matrix(p[None, :], rows, radiation)[0] - data
        return np.r_[solve_triangular(obs_root, diff, lower=True), offset]

    fitted = least_squares(residual, np.zeros(3))
    if not fitted.success:
        raise ArithmeticError(fitted.message)
    return float(fitted.fun @ fitted.fun)


def run(folder):
    rows, cov = d.observations()
    cov = np.array(cov)
    data = np.array([r.value for r in rows])
    parameters, weights = chain_parameters(folder)
    cmb, cal_cov = d.calibration()
    local, local_cov = d.local_calibration(cmb, cal_cov)
    profiles = {
        model: {
            str(rad): profile_score(rows, data, cov, np.array(p), pcov, rad)
            for rad in (0.0, 0.0001)
        }
        for model, p, pcov in (("local", local, local_cov), ("microwave", cmb, cal_cov))
    }

    def fit(matter):
        return records.fit_scale(rows, cov, d.LOCAL_RATE, matter)

    best = minimize_scalar(
        lambda m: fit(m)["shape_chi_squared"],
        bounds=(0.1, 0.6),
        method="bounded",
        options={"xatol": 1e-10},
    ).x
    result = fit(best)
    step = 0.0001
    low, high = fit(best - step), fit(best + step)
    matter_se = step * sqrt(
        2
        / (
            low["shape_chi_squared"]
            + high["shape_chi_squared"]
            - 2 * result["shape_chi_squared"]
        )
    )
    slope = (high["ruler_Mpc"] - low["ruler_Mpc"]) / (2 * step)
    shape_and_scale_se = hypot(result["bao_error_Mpc"], slope * matter_se)
    freedman_cov = np.array(local_cov)
    freedman_cov[0, 0] = hypot(1.22, 1.33, 0.70) ** 2
    freedman = records.forecast(rows, cov, [70.39, *cmb[1:]], freedman_cov)
    return {
        "posterior_rows": len(weights),
        "posterior_moment_chi_squared": nonlinear_scores(
            parameters, weights, rows, cov
        ),
        "profile_chi_squared_by_radiation_fraction": profiles,
        "red_giant_calibration_chi_squared": freedman.metrics["chi_squared"],
        "fit_desi_without_cmb": {
            "matter": best,
            "matter_se": matter_se,
            "hrd_Mpc": result["ruler_Mpc"] * d.LOCAL_RATE / 100,
            "hrd_se_Mpc": shape_and_scale_se * d.LOCAL_RATE / 100,
            "ruler_local_Mpc": result["ruler_Mpc"],
            "combined_error_Mpc": hypot(
                shape_and_scale_se, result["ruler_Mpc"] * d.LOCAL_ERROR / d.LOCAL_RATE
            ),
            "chi_squared": result["shape_chi_squared"],
            "degrees_of_freedom": len(rows) - 2,
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "chains",
        type=Path,
        help="directory with the eight microwave-only CLASS chain files",
    )
    print(json.dumps(run(parser.parse_args().chains), indent=2))
