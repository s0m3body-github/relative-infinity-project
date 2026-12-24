"""Recalibrate the moving electron mass on the DESI drag ruler using CLASS and HyRec."""

import argparse
import fcntl
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from math import exp, expm1, log1p
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, least_squares

from ..evolve import Solver, controls
from ..reservoir import electron_content
from . import bounds, dynamics


def summary(points, beta, epochs, model):
    vis = dynamics.at_redshift(points, epochs["z_visibility"], beta)
    qlog = vis.log_mass
    half_mass = log1p(expm1(qlog) / 2)
    half_z = (
        brentq(
            lambda z: dynamics.at_redshift(points, z, beta).log_mass - half_mass,
            0,
            epochs["z_visibility"],
        )
        if beta
        else None
    )
    absorber = dynamics.at_redshift(points, dynamics.ABSORBER_Z, beta)
    per_nucleon = float(electron_content(str(model.helium))[1]) * 510.99895
    return {
        **epochs,
        "beta": beta,
        "q_vis": exp(qlog),
        "q_initial": exp(points[0].log_mass),
        "half_release_z": half_z,
        "absorber_log_q": absorber.log_mass - points[-1].log_mass,
        "absorber_delta_mu": expm1(points[-1].log_mass - absorber.log_mass),
        "eta": float(bounds.earth_eta(beta)),
        "released_keV_per_nucleon": expm1(qlog) * per_nucleon,
        "kinetic_change_keV": (points[-1].kinetic - vis.kinetic) * per_nucleon,
        "work_keV": (points[-1].work - vis.work) * per_nucleon,
        "max_ledger_error": dynamics.ledger_error(points),
    }


def solve_curve(engine, parameters, beta, steps, temperature):
    p = parameters
    model = dynamics.Background(p["H0"], p["omegam"], p["omegabh2"], p["YHe"])
    points = dynamics.history(beta, model, steps=steps, temperature=temperature)
    e = model.electrons
    lines = [f"{len(points)} {points[0].log_a:.17g}"]
    for row in points:
        q = exp(row.log_mass)
        kinetic = row.kinetic * e
        dpressure = -6 * kinetic - e * beta * row.velocity * q
        lines.append(
            f"{q:.17g} {e * expm1(row.log_mass):.17g} {kinetic:.17g} {dpressure:.17g}"
        )
    table = "\n".join(lines) + "\n"
    config = {
        "H0": model.hubble,
        "omega_b": model.omega_b,
        "omega_cdm": model.matter * (model.hubble / 100) ** 2 - model.omega_b,
        "YHe": model.helium,
        "tau_reio": p["tau"],
        "T_cmb": dynamics.TCMB,
        "N_ur": 3.046,
        "varying_fundamental_constants": "instantaneous",  # dispatches to the tabulated hook
        "recombination": "HyRec",
        "compute damping scale": "yes",
        "thermodynamics_verbose": 1,
        "overwrite_root": "yes",
    }
    epochs = run_table(engine, config, table)
    return summary(points, beta, epochs, model)


def run_table(engine, config, table):
    """Run one private CLASS background with a content-addressed electron history."""
    key = hashlib.sha256(
        (engine.version + json.dumps(config, sort_keys=True) + table).encode()
    ).hexdigest()[:20]
    folder = engine.work / key
    folder.mkdir(parents=True, exist_ok=True)
    with (folder / "run.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        (folder / "electron_history.dat").write_text(table)
        epochs, _ = engine.execute(config, folder)
    return epochs


def fit(engine, parameters, steps=512, temperature=dynamics.INITIAL_TEMPERATURE):
    target = 100 * parameters["hrd"] / parameters["H0"]
    curves = {}

    def residual(b2):
        if b2 not in curves:
            curves[b2] = solve_curve(engine, parameters, b2**0.5, steps, temperature)
        return curves[b2]["sound_drag_Mpc"] - target

    # A coupling sign reversal leaves both the mass history and the force invariant.
    if residual(0.0) < 0:
        raise ValueError("This ruler is longer than the ordinary-electron prediction.")
    b2 = brentq(residual, 0.0, 105.0, xtol=2e-6)
    residual(b2)
    return curves[b2]


def generate(binary, work, workers):
    engine = Solver(binary, work, threads=1)

    def params(names, row):
        return dict(zip(names, map(float, row), strict=True))

    names, mean, cov = controls("galaxy electron")
    central = params(names, mean)
    fitted = fit(engine, central)
    print("High-rate fit", fitted["beta"], fitted["sound_drag_Mpc"], flush=True)
    # Use the same correlated directions as the previous ruler calibration.
    directions = np.linalg.cholesky(cov).T
    with ThreadPoolExecutor(max_workers=workers) as pool:
        trials = list(
            pool.map(
                lambda p: fit(engine, p),
                [params(names, mean + s * d) for d in directions for s in (-1, 1)],
            )
        )
    pairs = list(zip(trials[::2], trials[1::2], strict=True))
    errors = {
        k: float(np.linalg.norm([(b[k] - a[k]) / 2 for a, b in pairs])) for k in fitted
    }
    red_names, red_mean, _ = controls("red-giant electron")
    red = params(red_names, red_mean)

    def ordinary_residuals(prior):
        names, average, covariance = controls(prior)

        def distance(row):
            p = params(names, row)
            curve = solve_curve(engine, p, 0.0, 512, dynamics.INITIAL_TEMPERATURE)
            return curve["sound_drag_Mpc"] - 100 * p["hrd"] / p["H0"]

        shifts = [
            (distance(average + d) - distance(average - d)) / 2
            for d in np.linalg.cholesky(covariance).T
        ]
        # Constrain h*r_drag to its prediction, then find the smallest joint
        # calibration penalty. Marginalize amplitude and tilt, absent in HyRec.
        used = [names.index(k) for k in ("H0", "omegam", "omegabh2", "tau", "YHe")]
        scale = np.linalg.cholesky(covariance[np.ix_(used, used)])
        hrd = names.index("hrd")
        correlation = np.linalg.solve(scale, covariance[used, hrd])
        conditional_se = np.sqrt(covariance[hrd, hrd] - correlation @ correlation)

        def residual(u):
            row = average.copy()
            row[used] += scale @ u
            row[hrd] += correlation @ u
            return np.r_[u, distance(row) * row[0] / 100 / conditional_se]

        def jacobian(u):
            # CLASS prints the sound horizon to six decimal places.
            basis = np.eye(len(u)) * 0.02
            return np.array(
                [(residual(u + d) - residual(u - d)) / 0.04 for d in basis]
            ).T

        best = least_squares(residual, np.zeros(len(used)), jac=jacobian)
        if not best.success:
            raise ArithmeticError(best.message)
        profiled = average.copy()
        profiled[used] += scale @ best.x
        model_hrd = average[hrd] + correlation @ best.x + best.fun[-1] * conditional_se
        return {
            "predicted_minus_galaxy_Mpc": distance(average),
            "external_error_Mpc": float(np.linalg.norm(shifts)),
            "minimum_calibration_chi2": float(best.fun @ best.fun),
            "profile_H0": float(profiled[0]),
            "profile_omegam": float(profiled[1]),
            "profile_hrd": float(model_hrd),
        }

    return {
        "high_rate": fitted,
        "external_errors": errors,
        "controls": central,
        "one_sigma_directions": names,
        "displaced": [
            [
                {
                    k: row[k]
                    for k in (
                        "beta",
                        "q_vis",
                        "absorber_log_q",
                        "eta",
                        "sound_drag_Mpc",
                    )
                }
                for row in pair
            ]
            for pair in pairs
        ],
        "ordinary": solve_curve(
            engine, central, 0.0, 512, dynamics.INITIAL_TEMPERATURE
        ),
        "flight_limited": solve_curve(
            engine,
            central,
            bounds.flight_limit()[-1],
            512,
            dynamics.INITIAL_TEMPERATURE,
        ),
        "red_giant": fit(engine, red),
        "red_giant_ordinary": solve_curve(
            engine, red, 0.0, 512, dynamics.INITIAL_TEMPERATURE
        ),
        "fixed_mass_ruler": {
            prior: ordinary_residuals(prior)
            for prior in ("galaxy electron", "red-giant electron")
        },
        "refined": fit(engine, central, steps=1024),
        "cooler_start": fit(engine, central, temperature=1e6),
        "hotter_start": fit(engine, central, temperature=1e8),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "binary", type=Path, help="CLASS v3.4.4 with class-history.patch applied"
    )
    parser.add_argument("work", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    result = generate(args.binary, args.work, args.workers)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
