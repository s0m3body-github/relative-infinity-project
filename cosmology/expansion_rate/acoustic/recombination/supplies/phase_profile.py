"""Vary only the independently measured Hubble constant and check the finite propagation."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from math import exp, log, log1p, sqrt
from pathlib import Path

from scipy.integrate import solve_ivp

from ..evolve import controls
from ..scalar.dynamics import ABSORBER_Z, INITIAL_TEMPERATURE, TCMB, Background
from . import oscillator as osc
from .fit_oscillator import fit


def direct(p, mass, d, row):
    """Independently integrate the unreduced equations for x and p at fixed calibration."""
    bg = Background(p["H0"], p["omegam"], p["omegabh2"], p["YHe"])
    h0 = bg.hubble * 1000 / osc.MPC_M
    k = mass / (osc.HBAR_EV_S * h0)
    xi = sqrt(2 * row["initial_excess"] / d)
    model = osc.Model(k, d, bg.matter, bg.radiation, bg.electrons)
    history = osc.normalized_history(model, xi, intervals=4096, phase_step=0.04)
    norm = 1 + d * history["final_x"] ** 2 / 2
    bare = bg.electrons / norm
    cold = bg.matter - bg.electrons - history["final_field"]

    def rhs(n, state):
        x, p = state
        vol = exp(3 * n)
        a = exp(n)
        h = sqrt(
            (bg.radiation / a + cold + bare * (1 + d * x * x / 2)) / vol
            + 1
            - bg.matter
            - bg.radiation
            + ((p / vol) ** 2 + (k * x) ** 2) / 6
        )
        return p / (vol * h), -(k * k * vol + 3 * bare * d) * x / h

    epochs = [-log1p(z) for z in (osc.HYDROGEN_Z, ABSORBER_Z, 0.0)]
    sol = solve_ivp(
        rhs,
        (log(TCMB / INITIAL_TEMPERATURE), 0.0),
        [xi, 0.0],
        method="DOP853",
        atol=[1e-15, 1e-21],
        rtol=2e-11,
        t_eval=epochs,
    )
    if not sol.success:
        raise ArithmeticError(sol.message)
    xh, _, x = sol.y[0]
    v = sol.y[1, -1]
    actual = 1 + d * x * x / 2
    return {
        "omega_phi_h2": ((k * x) ** 2 + v * v) / 6 * (bg.hubble / 100) ** 2,
        "hydrogen_ppm": 1e6 * (actual / (1 + d * xh * xh / 2) - 1),
        "clock_drift_yr": -d * x * v * h0 * osc.YEAR_S / actual,
    }


def generate(binary, work, workers):
    names, mean, _ = controls("galaxy electron")
    p = dict(zip(names, map(float, mean), strict=True))
    mass, d = 1e-29, 16
    offsets = range(-40, 41)
    jobs = [
        (binary, work, dict(p, H0=p["H0"] + i * 0.0005), mass, d, 1024, 0.16)
        for i in offsets
    ]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = list(pool.map(fit, jobs))
    entries = [
        {
            "H0": job[2]["H0"],
            **{
                k: r[k]
                for k in (
                    "r_drag_Mpc",
                    "q_vis",
                    "hydrogen_ppm",
                    "clock_drift_yr",
                    "eta",
                    "omega_phi_h2",
                )
            },
        }
        for job, r in zip(jobs, rows, strict=True)
    ]
    fine = fit((binary, work, p, mass, d, 4096, 0.04))
    keys = ("omega_phi_h2", "hydrogen_ppm", "clock_drift_yr")
    return {
        "benchmark": "1e-29 d=16",
        "H0_profile": entries,
        "fine_grid": {k: fine[k] for k in keys},
        "direct_ode_at_fine_calibration": direct(p, mass, d, fine),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, default=5)
    args = parser.parse_args()
    result = generate(args.binary, args.work, args.workers)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
