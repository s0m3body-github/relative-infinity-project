"""Interpolate the published 3D convection correction and time-weighted stellar masses."""

import re
from math import log10
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import brentq, minimize, minimize_scalar
from .lines import parameters
from .. import optical, records

# Tremblay et al. (2015), Tables 3 and 4, columns log(g)=5.0, 5.5, 6.0, 6.5.
TS = np.arange(6000.0, 11501.0, 500)
GS = np.array([5.0, 5.5, 6.0, 6.5])
DT = [
    [6, 12, 13, 24],
    [-33, -19, -11, 7],
    [-64, -6, 5, 21],
    [-203, -50, -19, 16],
    [-460, -202, -105, -66],
    [-555, -425, -197, -152],
    [-288, -564, -338, -154],
    [-99, -243, -557, -151],
    [0, -155, -237, -466],
    [0, 78, -116, -211],
    [0, 0, 136, 13],
    [0, 0, 0, 123],
]
DG = [
    [0.010, -0.019, -0.017, -0.018],
    [-0.023, -0.037, -0.040, -0.024],
    [-0.128, -0.117, -0.122, -0.134],
    [-0.239, -0.225, -0.215, -0.239],
    [-0.218, -0.316, -0.315, -0.350],
    [-0.064, -0.181, -0.302, -0.340],
    [-0.035, 0.054, -0.199, -0.283],
    [0.001, 0.006, 0.056, -0.150],
    [0, 0.044, 0.021, 0.004],
    [0, 0.037, 0.027, 0.002],
    [0, 0, 0.034, 0.007],
    [0, 0, 0, 0.024],
]
CORRECTION = RegularGridInterpolator((TS, GS), np.stack((DT, DG), axis=-1))


def physical(t, g):
    return np.array([t, g]) + CORRECTION((t, g))


class Masses:
    def __init__(self, out):
        records = []
        for line in (out / "elm.tsv").read_text().splitlines():
            if re.match(r"^\s*[34]\.\d+\t", line):
                a, b, c, d, *_ = line.split("\t")
                records.append(
                    (
                        float(a),
                        float(b),
                        float(c) if c.strip() else np.nan,
                        float(d) if d.strip() else np.nan,
                    )
                )
        x, y = (sorted({r[k] for r in records}) for k in (0, 1))
        v = np.full((len(x), len(y), 2), np.nan)
        for t, g, m, e in records:
            v[x.index(t), y.index(g)] = (m, e)
        self.model = RegularGridInterpolator((x, y), v)

    def at(self, t, g, correct=True):
        if correct:
            t, g = physical(t, g)
        m, e = self.model((log10(t), g))
        if not np.isfinite(m + e):
            raise ValueError("No published evolutionary fit at this point")
        return float(m), float(e)


def limits(prof, fit, masses, grid_sd=0, threshold=5.99146):
    # Optimize the actual joint pixel likelihood, profiling the zero velocity too.
    # Work in scaled variables to avoid loss of precision in the finite differences.
    centre = parameters(fit)
    scale = max(1.0, fit["chi2"] / fit["dof"])
    steps = np.array([0.10, 0.10, 20.0])

    def at(x):
        t, g, v = centre + x * steps
        m, e = masses.at(t * 1000, g)
        return m + grid_sd * e

    def budget(x):
        return threshold - (prof.chi(centre + x * steps) - fit["chi2"]) / scale

    extrema = []
    for sign in (1, -1):
        solutions = []
        for start in ([0.0, 0.0, 0.0], [0.0, -0.35 * sign, 0.0]):
            r = minimize(
                lambda x: sign * 100 * at(x),
                start,
                method="SLSQP",
                constraints=[dict(type="ineq", fun=budget)],
                bounds=[(-5, 5), (-3, 3), (-3, 3)],
                options=dict(ftol=1.0e-9, maxiter=150),
            )
            if r.success and budget(r.x) > -1.0e-5:
                solutions.append(r)
        if not solutions:
            raise ValueError("No verified point on spectral contour")
        best = min(solutions, key=lambda s: s.fun)
        t, g, v = centre + best.x * steps
        extrema.append(
            dict(
                mass=at(best.x),
                temperature=1000 * t,
                log_g=g,
                shift_km_s=v,
                delta_chi2_scaled=threshold - budget(best.x),
            )
        )
    return extrema


def joint_timing(prof, fit, masses, correlations=None):
    # Diagnostic likelihood using independent Gaussian q, grid scatter and radio errors.
    # A separate witness at fixed q and zero track offset avoids these assumptions.
    v = optical.velocities()
    q0 = v["ratio"]
    dq = v["ratio_sd"]
    _, obs, _ = records.chime_band()
    obs = float(obs)
    centre = parameters(fit)
    scale = max(1.0, fit["chi2"] / fit["dof"])

    def pieces(x):
        t, g, v = centre + np.array([0.1, 0.1, 15]) * x[:3]
        zq = x[3]
        if correlations is not None:
            rho = np.array(correlations)
            inverse = np.linalg.inv([[1, fit["correlation"]], [fit["correlation"], 1]])
            standardized = [
                (t - centre[0]) * 1000 / fit["sd_K"],
                (g - centre[1]) / fit["sd_dex"],
            ]
            zq = rho @ inverse @ standardized + np.sqrt(1 - rho @ inverse @ rho) * x[3]
        q = q0 + dq * zq
        m, e = masses.at(t * 1000, g)
        decay = records.material(records.PDAYS, m + e * x[4], q)
        return [
            (prof.chi((t, g, v)) - fit["chi2"]) / scale,
            x[3] ** 2,
            x[4] ** 2,
            ((decay - obs) / 7) ** 2,
        ], decay

    res = minimize(
        lambda x: sum(pieces(x)[0]),
        np.zeros(5),
        bounds=[(-5, 5), (-3, 3), (-3, 3), (-5, 5), (-5, 5)],
        method="Powell",
        options={"xtol": 1.0e-7, "ftol": 1.0e-9},
    )
    if not res.success:
        raise ValueError(res.message)
    terms, decay = pieces(res.x)
    return dict(
        delta_chi2=sum(terms),
        spectral=terms[0],
        velocity=terms[1],
        stellar_grid=terms[2],
        radio=terms[3],
        compromise_decay=decay,
    )


def fixed_mass(prof, fit, masses, target):
    # Best optical fit at one specified mass (velocity zero point remains profiled).
    centre = parameters(fit)
    steps = np.array([0.1, 0.1, 20])

    def at(x):
        t, g, v = centre + x * steps
        return masses.at(t * 1000, g)[0]

    def objective(x):
        return (prof.chi(centre + x * steps) - fit["chi2"]) / max(
            1.0, fit["chi2"] / fit["dof"]
        )

    candidates = []
    gs = np.arange(5.02, 6.501, 0.025)
    for t in np.arange(8000.0, 11501.0, 125.0):
        vals = []
        for g in gs:
            try:
                vals.append(masses.at(t, g)[0] - target)
            except ValueError:
                vals.append(np.nan)
        for g1, g2, m1, m2 in zip(gs[:-1], gs[1:], vals[:-1], vals[1:]):
            if m1 * m2 <= 0:
                g = brentq(lambda g: masses.at(t, g)[0] - target, g1, g2)
                vel = minimize_scalar(
                    lambda v: prof.chi((t / 1000, g, v)),
                    bounds=(-60, 60),
                    method="bounded",
                )
                candidates.append(
                    (vel.fun, (np.array([t / 1000, g, vel.x]) - centre) / steps)
                )
    best = []
    for _, start in sorted(candidates, key=lambda pair: pair[0])[:3]:
        result = minimize(
            objective,
            start,
            method="SLSQP",
            bounds=[
                ((8 - centre[0]) / 0.1, (11.5 - centre[0]) / 0.1),
                ((5.01 - centre[1]) / 0.1, (6.5 - centre[1]) / 0.1),
                (-4, 4),
            ],
            constraints=[dict(type="eq", fun=lambda x: 100 * (at(x) - target))],
            options=dict(ftol=1.0e-8, maxiter=200),
        )
        if result.success and abs(at(result.x) - target) < 1.0e-7:
            best.append(result)
    if not best:
        raise ValueError("No compatible constrained stellar fit")
    res = min(best, key=lambda r: r.fun)
    t, g, v = centre + res.x * steps
    return dict(
        mass=target,
        temperature=t * 1000,
        log_g=g,
        shift_km_s=v,
        delta_chi2_scaled=objective(res.x),
    )
