"""Integrate a polar J2 orbit with the measured period and accumulate spin independently."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root

from .transport import ANGLE, GM, J2, PERIOD, YEAR, C, R, rate


def run(period, step):
    t = float(period) * 60
    mu, c, re, j = map(float, (GM, C, R, J2))

    def deriv(_, s):
        x, z, vx, vz = s[:4]
        r = np.hypot(x, z)
        k = 1.5 * j * (re / r) ** 2
        gx = -mu * x / r**3 * (1 + k * (1 - 5 * (z / r) ** 2))
        gz = -mu * z / r**3 * (1 + k * (3 - 5 * (z / r) ** 2))
        spin = 1.5 * (vz * gx - vx * gz) / c**2
        return [vx, vz, gx, gz, spin, r, 1 / (2 / r - (vx * vx + vz * vz) / mu)]

    def quarter(state):
        y = [state[0], 0.0, 0.0, state[1], 0.0, 0.0, 0.0]
        sol = solve_ivp(
            deriv,
            (0, t / 4),
            y,
            method="DOP853",
            rtol=3e-13,
            atol=[1.0e-10, 1.0e-10, 1.0e-13, 1.0e-13, 1.0e-21, 1.0e-8, 1.0e-8],
            max_step=step,
        )
        if not sol.success:
            raise ArithmeticError(sol.message)
        return sol.y[:, -1]

    def conditions(state):
        y = quarter(state)
        return [y[0] / 7000, y[3] / 7]

    rk = (mu * (t / (2 * np.pi)) ** 2) ** (1 / 3)
    result = root(conditions, [rk, np.sqrt(mu / rk)], tol=1.0e-12)
    if np.max(np.abs(conditions(result.x))) > 1.0e-12:
        raise ArithmeticError(result.message)
    y = quarter(result.x)
    return {
        "period_min": float(period),
        "max_step_s": step,
        "equator_radius_km": result.x[0],
        "equator_speed_km_s": result.x[1],
        "mean_radius_km": 4 * y[5] / t,
        "mean_osculating_semimajor_km": 4 * y[6] / t,
        "numerical_drift_mas_year": 4 * y[4] / t * YEAR * ANGLE / np.pi,
        "first_order_drift_mas_year": rate(period),
        "pole_x_km": y[0],
        "pole_vertical_speed_km_s": y[3],
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--out", type=Path, default=Path(__file__).parent / "data/orbit_check.json"
    )
    args = p.parse_args()
    args.out.write_text(
        json.dumps([run(PERIOD, h) for h in (90.0, 45.0)], indent=2) + "\n"
    )
