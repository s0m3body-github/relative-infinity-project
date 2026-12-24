"""One stationary state for material motion, clocks, apparent directions and light."""

import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, least_squares
from .. import fit

LAWS = ("exp", "gr", "reciprocal", "flat", "quadratic")
C = fit.LIGHT


def local(law, u):
    """Clock f, ruler h, -d log f/du and d log h/du at u=GM/(r c²)."""
    if law == "alternating":
        # Isotropic exterior chart of the alternating areal rings (0 <= u < 2).
        # Use the available fraction for the clock and its derivative.
        h = (1 + u / 2) ** 2
        b = 1 / (1 + u / 2)
        available = 1 - 2 * u / h
        return np.sqrt(available), h, (1 - u * b) / (h * available), b
    if law == "harmonic":
        # Retain the exponential clock, require harmonic sqrt(h) in vacuum.
        return np.exp(-u), (1 + u / 2) ** 2, 1.0, 1 / (1 + u / 2)
    if law == "gr":
        return (
            (1 - u / 2) / (1 + u / 2),
            (1 + u / 2) ** 2,
            1 / (1 - u * u / 4),
            1 / (1 + u / 2),
        )
    if law == "reciprocal":
        f = (1 - u / 2) / (1 + u / 2)
        a = 1 / (1 - u * u / 4)
        return f, 1 / f, a, a
    if law == "flat":
        return np.exp(-u), 1.0, 1.0, 0.0
    if law == "quadratic":
        return np.exp(-u - u * u / 2), np.exp(u), 1 + u, 1.0
    if law != "exp":
        raise ValueError(law)
    return np.exp(-u), np.exp(u), 1.0, 1.0


def critical(law):
    def stationary(u):
        _, _, a, b = local(law, u)
        return (a + b) * u - 1

    u = brentq(stationary, 1.0e-5, 1.9, xtol=5.0e-15)
    f, h, *_ = local(law, u)
    return 1 / u, h / (u * f)


def angular(par):
    return par[0] / par[1] * 1.0e9 * fit.SOLAR_GM / (C * C)


def plane(law, par, rtol, *, material=None):
    # Osculating elements only initialize the 2000 state.
    million, period, e, t0 = par[0], par[2], par[3], par[4]
    mu = million * 1.0e6 * fit.SOLAR_GM
    n = 2 * math.pi / period
    a = (mu / n**2) ** (1 / 3)
    mean = -n * t0
    E = mean
    for _ in range(16):
        E -= (E - e * math.sin(E) - mean) / (1 - e * math.cos(E))
    x, y = math.cos(E), math.sin(E)
    b = math.sqrt(1 - e * e)
    scale = n * a / (1 - e * x)
    start = (a * (x - e), a * b * y, -scale * y, scale * b * x)

    def rhs(t, state):
        x, y, v, w = state
        r = math.hypot(x, y)
        if material is not None:
            radial, drift, *_ = material(mu/(C*C*r), (v*v+w*w)/(C*C))
            drift *= (x*v+y*w)/(C*C)
            k = mu/r**3
            return v, w, k*(-radial*x+drift*v), k*(-radial*y+drift*w)
        f, h, A, B = local(law, mu / (C * C * r))
        radial = -A * (f / h) ** 2 - B * (v * v + w * w) / C**2
        drift = 2 * (A + B) * (x * v + y * w) / C**2
        k = mu / r**3
        return v, w, k * (radial * x + drift * v), k * (radial * y + drift * w)

    segments = []
    for end in (-6, 20):
        sol = solve_ivp(
            rhs,
            (0, end),
            start,
            method="DOP853",
            rtol=rtol,
            atol=0.1 * rtol,
            dense_output=True,
        )
        if not sol.success:
            raise ArithmeticError(sol.message)
        segments.append(sol.sol)

    def at(times):
        if np.any((times < -6) | (times > 20)):
            raise ValueError("Outside orbital interval")
        early = times < 0
        z = np.empty((4, len(times)))
        for segment, mask in zip(segments, (early, ~early)):
            if np.any(mask):
                z[:, mask] = segment(times[mask])
        return z

    return at


def traces(law, p, t, rtol, reading="full"):
    if reading not in ("full", "straight", "omitted"):
        raise ValueError(reading)
    at = plane(law, p, rtol)
    i, w, o = np.deg2rad(p[5:])
    ci, cw, co = np.cos([i, w, o])
    si, sw, so = np.sin([i, w, o])
    Q = np.array(
        [
            [so * cw + co * sw * ci, -so * sw + co * cw * ci],
            [co * cw - so * sw * ci, -co * sw - so * cw * ci],
            [sw * si, cw * si],
        ]
    )
    q = p[0] * 1.0e6 * fit.SOLAR_GM / C**2
    ell = 0.0 if reading == "straight" else q * (1 + local(law, 0.0)[3])
    em = t.copy()
    # Plane wave reception, positive z recedes. Fix the delay zero at r-z=1000 AU.
    for _ in range(4):
        z = at(em)
        path = np.hypot(*z[:2]) - Q[2] @ z[:2]
        em = t - (Q[2] @ z[:2] - ell * np.log(path / 1000)) / C
    z = at(em)
    xyz, vel = Q @ z[:2], Q @ z[2:]
    r = np.hypot(*z[:2])
    f, h, *_ = local(law, q / r)
    vz = vel[2]
    rdot = (z[0] * z[2] + z[1] * z[3]) / r
    lens = ell / (r - xyz[2])
    emission = vz + lens * (vz - rdot)
    if reading == "straight":
        spec = vz + C * (q / r + np.sum(vel**2, axis=0) / (2 * C * C))
    elif reading == "omitted":
        spec = emission
    else:
        proper = np.sqrt(f * f - (h / C) ** 2 * np.sum(vel**2, axis=0))
        spec = (emission + C * (1 - proper)) / proper
    return -xyz[0] * (1 + lens) / p[1], xyz[1] * (1 + lens) / p[1], spec * fit.KMS


def solve(a, law, reading="full", start=fit.START, rtol=2e-12, precision="central"):
    def resid(p, final=False):
        x, y, v = traces(law, p, a.dates, rtol, reading)
        t = a.dates[: a.na]
        base = a.white(x[: a.na], y[: a.na], v[a.na :])
        coeff = np.linalg.lstsq(a.design, a.obs - base, rcond=None)[0]
        delta = base + a.design @ coeff - a.obs
        if not final:
            return delta
        ra = x[: a.na] + coeff[0] + coeff[1] * t
        dec = y[: a.na] + coeff[2] + coeff[3] * t
        speed = v[a.na :] + coeff[4] + a.nirc * coeff[5]
        held = np.r_[ra[~a.a], dec[~a.a], speed[~a.b]]
        return p, coeff, held, base + a.design @ coeff, float(delta @ delta)

    sol = least_squares(
        resid,
        start,
        bounds=fit.LIMITS,
        x_scale="jac",
        jac="3-point",
        diff_step=(1e-6 if precision == "central" else 3e-7),
        max_nfev=130,
        ftol=2e-12,
        xtol=2e-12,
    )
    if not sol.success or np.any(sol.active_mask):
        raise ArithmeticError("Unresolved fit")
    return resid(sol.x, True)
