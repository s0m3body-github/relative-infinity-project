"""Predict 2018 S0-2 spectra after fitting earlier velocities and astrometry."""

import argparse
import csv
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares
from scipy.spatial.distance import cdist

from . import observations

AU = 149597870700.0
YEAR = 31557600.0
KMS = AU / YEAR / 1000
LIGHT = 299792.458 / KMS
SOLAR_GM = 1.3271244004127942e20 * YEAR**2 / AU**3
# Broad optimizer starting guesses. Only training data enter the objective.
START = (4.0, 8.0, 16.0, 0.88, 18.38, 134.0, 66.0, 227.0)
LIMITS = ([1, 4, 14, 0.6, 17, 100, 20, 180], [8, 12, 19, 0.97, 20, 165, 110, 270])


@lru_cache(maxsize=32)
def planar(million, period, e, t0, rtol):
    mu = million * 1e6 * SOLAR_GM
    n = 2 * np.pi / period
    a = (mu / n**2) ** (1 / 3)
    mean = -n * t0
    eccentric = mean
    for _ in range(16):
        eccentric -= (eccentric - e * np.sin(eccentric) - mean) / (
            1 - e * np.cos(eccentric)
        )
    co, si = np.cos(eccentric), np.sin(eccentric)
    b = np.sqrt(1 - e * e)
    scale = n * a / (1 - e * co)
    start = (a * (co - e), a * b * si, -scale * si, scale * b * co)

    def rhs(t, state):
        x, y, vx, vy = state
        r = np.hypot(x, y)
        grav = mu / r**3
        corr = (4 * mu / r - vx * vx - vy * vy) / LIGHT**2 - 1
        drag = 4 * (x * vx + y * vy) / LIGHT**2
        return vx, vy, grav * (corr * x + drag * vx), grav * (corr * y + drag * vy)

    result = []
    for end in (-6, 20):
        solution = solve_ivp(
            rhs,
            (0, end),
            start,
            method="DOP853",
            rtol=rtol,
            atol=rtol * 0.1,
            dense_output=True,
        )
        if not solution.success:
            raise ArithmeticError(solution.message)
        result.append(solution.sol)
    return result


def orbit(par, dates, rtol):
    mass, dist, period, e, t0, inc, omega, node = par
    incl, arg, node = np.deg2rad([inc, omega, node])
    ci, si = np.cos(incl), np.sin(incl)
    cw, sw = np.cos(arg), np.sin(arg)
    cn, sn = np.cos(node), np.sin(node)
    project = np.array(
        [
            [sn * cw + cn * sw * ci, -sn * sw + cn * cw * ci],
            [cn * cw - sn * sw * ci, -cn * sw - sn * cw * ci],
            [sw * si, cw * si],
        ]
    )
    before, after = planar(mass, period, e, t0, rtol)

    def evaluated(t):
        result = np.empty((4, len(t)))
        early = t < 0
        if early.any():
            result[:, early] = before(t[early])
        if (~early).any():
            result[:, ~early] = after(t[~early])
        return result

    emission = dates.copy()
    for _ in range(4):
        emission = dates - project[2] @ evaluated(emission)[:2] / LIGHT
    xyv = evaluated(emission)
    pos = project @ xyv[:2]
    vel = project @ xyv[2:]
    mu = mass * 1e6 * SOLAR_GM
    # The exchange clock yields load/2 and v²/2c² in the stationary time.
    load = 2 * mu / (LIGHT**2 * np.linalg.norm(pos, axis=0))
    kinetic = np.sum(vel**2, axis=0) / LIGHT**2
    exchange = observations.spectral_clock_term(load, kinetic)
    standard = (
        (mu / np.linalg.norm(pos, axis=0) + np.sum(vel**2, axis=0) / 2) / LIGHT * KMS
    )
    return (
        -pos[0] / dist,
        pos[1] / dist,
        vel[2] * KMS,
        exchange,
        standard,
        load,
        kinetic,
    )


class Calibration:
    def __init__(
        self,
        include_late_rv=False,
        include_late_sky=False,
        correlation=0.0,
        rtol=2e-10,
        astrometry=None,
        keep_confused=False,
    ):
        self.rv = observations.spectra()
        ast = observations.positions() if astrometry is None else astrometry
        # The authors exclude the confused bright Sgr A* epoch, retained in Data S2.
        ast = [r for r in ast if keep_confused or r[0] != "2018-09-03"]
        self.na = len(ast)
        self.dates = (
            np.array([r[1] for r in ast] + [r.mjd for r in self.rv]) - 51544.5
        ) / 365.25
        self.a = np.array([include_late_sky or r[0] < "2018" for r in ast])
        self.b = np.array([include_late_rv or r.date < "2018" for r in self.rv])
        self.late = np.array([r.date >= "2018" for r in self.rv])
        self.x, self.sx, self.y, self.sy = (
            np.array([r[k] * 1000 for r in ast]) for k in range(2, 6)
        )
        self.v = np.array([r.velocity for r in self.rv])
        self.sv = np.array([r.sigma for r in self.rv])
        self.nirc = np.array([r.instrument == "NIRC2" for r in self.rv])
        sky = np.column_stack([self.x[self.a], self.y[self.a]])
        rho = (1 - correlation) * np.eye(len(sky)) + correlation * np.exp(
            -cdist(sky, sky) / 28.0
        )
        self.chol = np.linalg.cholesky(rho)
        self.rtol = rtol
        self.obs = self.white(self.x, self.y, self.v)
        t = self.dates[: self.na]
        za, zv = np.zeros(self.na), np.zeros(len(self.rv))
        self.design = np.column_stack(
            [
                self.white(*cols)
                for cols in [
                    (za + 1, za, zv),
                    (t, za, zv),
                    (za, za + 1, zv),
                    (za, t, zv),
                    (za, za, zv + 1),
                    (za, za, self.nirc),
                ]
            ]
        )

    def white(self, x, y, v):
        def sky(res, err):
            return solve_triangular(
                self.chol, (res / err)[self.a], lower=True, check_finite=False
            )

        return np.r_[sky(x, self.sx), sky(y, self.sy), (v / self.sv)[self.b]]

    def evaluate(self, par, amplitude, reference, coeff=None):
        x, y, v, exchange, gr, _, _ = orbit(par, self.dates, self.rtol)
        sig = (gr if reference else exchange)[self.na :]
        base = self.white(x[: self.na], y[: self.na], v[self.na :])
        if amplitude is None:
            col = self.white(np.zeros(self.na), np.zeros(self.na), sig)
            design = np.column_stack([self.design, col])
        else:
            base = base + self.white(
                np.zeros(self.na), np.zeros(self.na), amplitude * sig
            )
            design = self.design
        if coeff is None:
            coeff = np.linalg.lstsq(design, self.obs - base, rcond=None)[0]
        amp = coeff[-1] if amplitude is None else amplitude
        forecast = v[self.na :] + amp * sig + coeff[4] + self.nirc * coeff[5]
        return base + design @ coeff - self.obs, coeff, forecast, sig

    def fit(self, amplitude, reference=False, uncertainty=True, start=START):
        result = least_squares(
            lambda p: self.evaluate(p, amplitude, reference)[0],
            start,
            bounds=LIMITS,
            x_scale="jac",
            diff_step=1.5e-6,
            max_nfev=100,
            ftol=1e-10,
            xtol=1e-10,
        )
        if not result.success:
            raise ArithmeticError(result.message)
        residual, coeff, pred, sig = self.evaluate(result.x, amplitude, reference)
        held = (pred - self.v)[self.late]
        info = {
            "orbit": result.x.tolist(),
            "linear": coeff.tolist(),
            "n_sky": int(self.a.sum()),
            "n_rv": int(self.b.sum()),
            "fit_chi2": float(residual @ residual),
            "forecast_mean": float(np.mean(held)),
            "forecast_rms": float(np.mean(held**2) ** 0.5),
            "forecast_chi2_at_fixed_orbit": float(
                np.sum((held / self.sv[self.late]) ** 2)
            ),
        }
        if uncertainty:
            joint = np.r_[result.x, coeff]
            columns = []
            for j, value in enumerate(joint):
                step = 2e-6 * max(1.0, abs(value))

                def both(delta, column=j):
                    shifted = joint.copy()
                    shifted[column] += delta
                    fit_res, _, rv, _ = self.evaluate(
                        shifted[:8], amplitude, reference, shifted[8:]
                    )
                    return np.r_[fit_res, rv[self.late]]

                columns.append((both(step) - both(-step)) / (2 * step))
            jac = np.column_stack(columns)
            n = len(residual)
            _, singular, vt = np.linalg.svd(jac[:n], full_matrices=False)
            covariance = (vt.T / singular**2) @ vt
            if amplitude is None:
                info["clock_amplitude_linearized_se"] = float(
                    np.sqrt(covariance[-1, -1])
                )
            if not self.b[self.late].any():
                predictive = jac[n:] @ covariance @ jac[n:].T + np.diag(
                    self.sv[self.late] ** 2
                )
                info["predictive_covariance_km2_s2"] = predictive.tolist()
                info["predictive_chi2"] = float(
                    held @ np.linalg.solve(predictive, held)
                )
        return pred, sig, info


def reproduce(out, rtol=2e-10):
    out.mkdir(parents=True, exist_ok=True)
    results = {}
    primary = Calibration(rtol=rtol)
    eq, sig, results["exchange"] = primary.fit(1)
    # Both mathematical expressions agree at the retained order. Evaluate the GR
    # expression on the same optimum, avoiding optimizer noise as a model difference.
    _, _, gr, _ = primary.evaluate(np.array(results["exchange"]["orbit"]), 1, True)
    base, _, results["no_clock_terms"] = primary.fit(0)
    starts = []
    for seed in (
        (3.5, 7.2, 15.5, 0.84, 17.8, 130.0, 55.0, 215.0),
        (4.5, 8.5, 16.7, 0.90, 19.1, 140.0, 75.0, 240.0),
    ):
        for amp, nominal in ((1, eq), (0, base)):
            trial, _, info = primary.fit(amp, uncertainty=False, start=seed)
            starts.append(
                {
                    "initial_orbit": seed,
                    "clock_amplitude": amp,
                    "forecast_rms_km_s": info["forecast_rms"],
                    "max_forecast_change_km_s": float(
                        np.max(np.abs(trial - nominal)[primary.late])
                    ),
                }
            )
    results["starting_orbit_sensitivity"] = starts
    for cov in (0.0, 0.55):
        cal = Calibration(True, True, cov, rtol)
        _, _, info = cal.fit(None)
        results["full_free_correlated" if cov else "full_free_diagonal"] = info
    cal = Calibration(correlation=0.55, rtol=rtol)
    for amp, label in ((1, "exchange"), (0, "no_clock_terms")):
        _, _, results["correlated_training_" + label] = cal.fit(amp)
    flagged = Calibration(True, True, 0.55, rtol, keep_confused=True)
    _, _, results["full_free_with_confused_epoch"] = flagged.fit(None)
    frames = observations.reference_frames()
    frame_results = {}
    for name, rows in frames.items():
        fit = Calibration(True, True, 0.55, rtol, rows)
        _, _, info = fit.fit(None, uncertainty=name == "All Seven Masers")
        frame_results[name] = info
    deleted = np.array(
        [v["linear"][-1] for k, v in frame_results.items() if k.startswith("No ")]
    )
    results["maser_jackknife"] = {
        "fits": frame_results,
        "amplitude_systematic": float(
            np.sqrt((len(deleted) - 1) * np.mean((deleted - deleted.mean()) ** 2))
        ),
    }
    components = orbit(np.array(results["exchange"]["orbit"]), primary.dates, rtol)
    loads, kinetic = (v[primary.na :] for v in components[-2:])
    with (out / "velocities.csv").open("w", newline="") as fp:
        table = csv.writer(fp)
        table.writerow(
            [
                "date",
                "mjd",
                "instrument",
                "split",
                "measured_km_s",
                "sigma_km_s",
                "clock_term_km_s",
                "clock_free_term_on_exchange_orbit_km_s",
                "load",
                "speed_squared_over_c2",
                "exchange_km_s",
                "gr_km_s",
                "control_km_s",
                "exchange_minus_measured",
                "gr_minus_measured",
                "exchange_minus_gr",
                "control_minus_measured",
            ]
        )
        for i, r in enumerate(primary.rv):
            values = [
                sig[i],
                eq[i] - sig[i],
                loads[i],
                kinetic[i],
                eq[i],
                gr[i],
                base[i],
                eq[i] - r.velocity,
                gr[i] - r.velocity,
                eq[i] - gr[i],
                base[i] - r.velocity,
            ]
            table.writerow(
                [
                    r.date,
                    r.mjd,
                    r.instrument,
                    "test" if primary.late[i] else "fit",
                    r.velocity,
                    r.sigma,
                    *[f"{v:.17g}" for v in values],
                ]
            )
    (out / "fits.json").write_text(json.dumps(results, indent=2) + "\n")
    for k, v in results.items():
        if isinstance(v, dict) and "forecast_rms" in v:
            print(k, v["n_sky"], v["n_rv"], v["forecast_rms"], v["linear"][-1])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--rtol", type=float, default=2e-10)
    args = parser.parse_args()
    reproduce(args.out, args.rtol)
