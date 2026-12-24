"""Fit the initial displacement to the galaxy ruler at specified oscillator frequencies."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from math import expm1, log, log1p, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from ..evolve import Solver, controls
from ..scalar import bounds, dynamics
from ..scalar.calibrate import run_table
from . import oscillator as osc

MASSES = (1e-31, 1e-30, 1e-29)
CURVATURES = (1, 16)


def curve(engine, p, mass, d, amplitude, intervals, phase_step):
    bg = dynamics.Background(p["H0"], p["omegam"], p["omegabh2"], p["YHe"])
    h0 = bg.hubble * 1000 / osc.MPC_M
    model = osc.Model(
        mass / (osc.HBAR_EV_S * h0), d, bg.matter, bg.radiation, bg.electrons
    )
    xi = sqrt(2 * amplitude / d)
    flow = osc.normalized_history(model, xi, intervals=intervals, phase_step=phase_step)
    lines = [f"{len(flow['table'])} {flow['log_a'][0]:.17g}"]
    lines.extend(" ".join(f"{v:.17g}" for v in row) for row in flow["table"])
    params = {
        "H0": bg.hubble,
        "omega_b": bg.omega_b,
        "omega_cdm": (bg.matter - flow["final_field"]) * (bg.hubble / 100) ** 2
        - bg.omega_b,
        "YHe": bg.helium,
        "tau_reio": p["tau"],
        "T_cmb": dynamics.TCMB,
        "N_ur": 3.046,
        "varying_fundamental_constants": "instantaneous",
        "recombination": "HyRec",
        "compute damping scale": "yes",
        "thermodynamics_verbose": 1,
        "overwrite_root": "yes",
    }
    epochs = run_table(engine, params, "\n".join(lines) + "\n")
    vis = -log1p(epochs["z_visibility"])
    q = [row[0] for row in flow["table"]]
    qvis = float(np.interp(vis, flow["log_a"], q))
    field_vis = float(np.interp(vis, flow["log_a"], [row[2] for row in flow["table"]]))
    work_after = flow["pressure_work"][-1] - float(
        np.interp(vis, flow["log_a"], flow["pressure_work"])
    )
    electron_work = bg.electrons * (qvis - 1)
    half = (qvis + 1) / 2
    crossed = [
        i
        for i in range(1, len(q))
        if flow["log_a"][i] > vis and q[i - 1] > half >= q[i]
    ]
    half_z = None
    if crossed:
        i = crossed[0]
        n = flow["log_a"][i - 1] + (half - q[i - 1]) * (
            flow["log_a"][i] - flow["log_a"][i - 1]
        ) / (q[i] - q[i - 1])
        half_z = expm1(-n)
    x0, v0, rho0 = flow["readings"][0.0]
    norm = 1 + d * x0 * x0 / 2
    beta = d * x0 / norm
    xh, _, rhoh = flow["readings"][osc.HYDROGEN_Z]
    xa, _, rhoa = flow["readings"][dynamics.ABSORBER_Z]
    # At any given field energy x^2 <= 6 rho_phi / kappa^2.
    peak0, peakh, peaka = [3 * d * r / model.kappa**2 for r in (rho0, rhoh, rhoa)]
    return {
        "r_drag_Mpc": epochs["sound_drag_Mpc"],
        "z_vis": epochs["z_visibility"],
        "initial_excess": amplitude,
        "q_vis": qvis,
        "half_z": half_z,
        "field_comoving_at_visibility_crit": field_vis,
        "present_field_crit": rho0,
        "electron_work_since_visibility_crit": electron_work,
        "pressure_work_by_field_crit": work_after,
        "electron_work_share_of_present_field": electron_work / rho0 if rho0 else 0.0,
        "omega_phi_h2": rho0 * (bg.hubble / 100) ** 2,
        "matter_share": rho0 / bg.matter,
        "hydrogen_ppm": 1e6 * expm1(log(norm) - log1p(d * xh * xh / 2)),
        "hydrogen_lo_ppm": -1e6 * peakh / (1 + peakh),
        "hydrogen_hi_ppm": 1e6 * peak0,
        "methanol_slope": log1p(d * xa * xa / 2) - log(norm),
        "methanol_lo": -log1p(peak0),
        "methanol_hi": log1p(peaka),
        "clock_drift_yr": -beta * v0 * h0 * osc.YEAR_S,
        "clock_abs_ceiling_yr": 3 * d * rho0 / model.kappa * h0 * osc.YEAR_S,
        "eta": float(bounds.earth_eta(beta)),
        "eta_ceiling": float(bounds.earth_eta(sqrt(2 * d * peak0))),
        "period_Myr": 2 * np.pi * osc.HBAR_EV_S / mass / osc.YEAR_S / 1e6,
        "ledger_error_crit": flow["ledger_error"],
    }


def fit(job):
    binary, work, p, mass, d, intervals, phase_step = job
    engine = Solver(binary, work, threads=1)
    target = 100 * p["hrd"] / p["H0"]
    cache = {}

    def error(a):
        if a not in cache:
            cache[a] = curve(engine, p, mass, d, a, intervals, phase_step)
        return cache[a]["r_drag_Mpc"] - target

    root = brentq(error, 0.0, 0.16, xtol=3e-8)
    error(root)
    return cache[root]


def generate(binary, work, workers):
    names, mean, cov = controls("galaxy electron")

    def parameters(x):
        return dict(zip(names, map(float, x), strict=True))

    displacements = np.linalg.cholesky(cov).T
    scenarios = {
        "central": (parameters(mean), 1024, 0.16),
        "refined": (parameters(mean), 2048, 0.08),
    }
    for i, offset in enumerate(displacements):
        for side in (-1, 1):
            scenarios[f"{names[i]} {side:+d}"] = (
                parameters(mean + side * offset),
                1024,
                0.16,
            )
    cases = [(m, d) for m in MASSES for d in CURVATURES]
    keys, jobs = [], []
    for m, d in cases:
        for label, (p, n, step) in scenarios.items():
            keys.append((m, d, label))
            jobs.append((binary, work, p, m, d, n, step))
    result = {f"{m:.0e} d={d}": {} for m, d in cases}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for (m, d, label), row in zip(keys, pool.map(fit, jobs), strict=True):
            entry = result[f"{m:.0e} d={d}"]
            if label in ("central", "refined"):
                entry[label] = row
            else:
                entry.setdefault("displacements", {})[label] = {
                    k: row[k]
                    for k in (
                        "omega_phi_h2",
                        "q_vis",
                        "half_z",
                        "hydrogen_ppm",
                        "hydrogen_lo_ppm",
                        "hydrogen_hi_ppm",
                        "eta",
                        "eta_ceiling",
                        "clock_drift_yr",
                        "clock_abs_ceiling_yr",
                        "methanol_slope",
                        "methanol_lo",
                        "methanol_hi",
                    )
                }
    for entry in result.values():
        variations = entry["displacements"]
        # Only smooth amplitudes and envelopes receive first-order propagated errors.
        entry["external_errors"] = {
            k: float(
                np.linalg.norm(
                    [
                        (variations[f"{n} +1"][k] - variations[f"{n} -1"][k]) / 2
                        for n in names
                    ]
                )
            )
            for k in (
                "omega_phi_h2",
                "q_vis",
                "half_z",
                "hydrogen_lo_ppm",
                "hydrogen_hi_ppm",
                "eta_ceiling",
                "clock_abs_ceiling_yr",
                "methanol_lo",
                "methanol_hi",
            )
        }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, default=5)
    args = parser.parse_args()
    result = generate(args.binary, args.work, args.workers)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
