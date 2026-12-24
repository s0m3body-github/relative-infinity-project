"""Enclose Stanford upper-arm and wide phases over the full common timing/position rectangle."""

from functools import cache
from math import expm1, factorial, pi
import sys
import numpy as np
from numpy.polynomial import chebyshev as cheb
from foundations.five_dimensional_model.clock_and_fall.ring import phase, records
from foundations.five_dimensional_model.clock_and_fall.ring.timing import trajectories
from .science import evidence, verdict

TARGETS = ((0.043118634, "upper"), (0.089483193, "upper"), (-0.002758772, "wide"))
NX, NT, NZ = 7, 14, 8
TIME, ANGLE = 640, 16
ZMIN, ZMAX, DZ = -16.0, 1.0, 0.02
LEFT = trajectories.offset_for_clearance(0.075, phase.INNER)
K = phase.RECOIL_MASS * phase.G * phase.MASS / phase.HBAR


def edges():
    corner = 26 * phase.RECOIL / phase.GRAVITY
    return np.r_[np.linspace(0, corner, 6)[:-1], np.linspace(corner, phase.T, 252)]


def basis(n):
    angles = pi * (np.arange(n) + 0.5) / n
    transform = 2 / n * np.cos(np.arange(n)[:, None] * angles)
    transform[0] /= 2
    return np.cos(angles), transform


@cache
def lebesgue(n):
    # Sum of absolute first-kind cardinal polynomials on a grid in angle. The
    # sum of their absolute angular derivatives is bounded by 2 sum(k).
    _, c = basis(n)
    angle = np.linspace(0, pi, 4097)
    values = np.cos(angle[:, None] * np.arange(n)) @ c
    return float(np.max(np.sum(abs(values), axis=1)) + pi * n * (n - 1) / 8192 + 1e-10)


def potential_table(x):
    nodes, c = basis(NZ)
    count = round((ZMAX - ZMIN) / DZ)
    zz = ZMIN + DZ * (np.arange(count)[:, None] + (1 + nodes) / 2)
    areas = [
        (np.hypot(r * np.cos(a) - x, r * np.sin(a)), r * wr * wa)
        for r, wr in phase.gauss4(phase.INNER, phase.OUTER, 1)
        for a, wa in phase.gauss4(-trajectories.ANGLE, trajectories.ANGLE, ANGLE)
    ]
    radii, weights = np.array(areas).T
    weights /= trajectories.ANGLE * (phase.OUTER**2 - phase.INNER**2) * phase.HEIGHT
    z = zz.ravel()[:, None]
    half = phase.HEIGHT / 2
    vals = (
        (np.arcsinh((z + half) / radii) - np.arcsinh((z - half) / radii)) @ weights
    ).reshape(zz.shape)
    coeff = vals @ c.T

    def potential(q):
        u = (q - ZMIN) / DZ
        idx = np.floor(u).astype(int)
        if np.min(idx) < 0 or np.max(idx) >= count:
            raise ValueError("Trajectory left certified potential table")
        return cheb.chebval(2 * (u - idx) - 1, coeff[idx].T, tensor=False)

    return potential


@cache
def flight():
    return np.asarray(
        phase.gauss4(-phase.T, 0.0, TIME) + phase.gauss4(0.0, phase.T, TIME)
    ).T


def predict(potential, delay):
    u, w = flight()
    speed = 26 * phase.RECOIL
    peak = max(0.0, delay - speed / phase.GRAVITY)
    split = speed * (phase.T - abs(u))
    offset = speed * (phase.T - peak) - phase.GRAVITY * (peak - delay) ** 2 / 2
    centre = -offset - phase.GRAVITY * (u - delay) ** 2 / 2
    baseline = 0.24 + phase.BRAGG_DRIFT * (u + phase.T)
    vals = []
    for h, channel in TARGETS:
        scale = 13 if channel == "upper" else 1
        mid = centre + h + (split if channel == "upper" else 0)
        a, b = mid + split / scale, mid - split / scale
        vals.append(
            float(
                -K
                * scale
                * (
                    w
                    @ (
                        potential(a)
                        - potential(b)
                        - potential(a - baseline)
                        + potential(b - baseline)
                    )
                )
            )
        )
    return vals


def allowance(width, scale):
    ri, ro = phase.INNER, phase.OUTER
    rho = 0.002
    rad = ri / 2
    angular = 0.4
    if (
        rho
        * (2 * phase.T * phase.GRAVITY + 30 * phase.RECOIL + phase.GRAVITY * rho / 2)
        >= ri / 2
        or 2 * ro * (-LEFT) * expm1(angular) >= ri**2 / 2
    ):
        raise ArithmeticError("Analytic radius does not cover the quadrature contour")
    w = 4 * 2 * phase.T * K * scale
    g = factorial(4) ** 4 / (9 * factorial(8) ** 2)
    spatial = (
        g
        * 2
        / ri
        * (
            2 * (ro + rad) / (ro + ri) * ((ro - ri) / rad) ** 8
            + (2 * trajectories.ANGLE / ANGLE / angular) ** 8
        )
    )
    zerr = 2 / ri * (DZ / (4 * ri)) ** NZ + lebesgue(NZ) * spatial
    time = g * 2 / ri * (phase.T / TIME / rho) ** 8
    # The kernel is bounded by 2/ri on complex apex discs of radius rho. Along
    # real horizontal or vertical displacements the normalized Nth derivative
    # is bounded by 1/ri**(N+1) from the Newton-kernel Legendre expansion.
    return (
        w * 4 / ri * (width / (4 * rho)) ** NT
        + lebesgue(NT) * w * 2 / ri * ((-LEFT) / (4 * ri)) ** NX
        + lebesgue(NT) * lebesgue(NX) * (w * (time + zerr) + 1e-6)
        + 1e-8
    )


def run(block):
    bx, tx = basis(NX)
    bt, tt = basis(NT)
    xs = LEFT * (1 - bx) / 2
    table = [potential_table(x) for x in xs]
    bounds = edges()
    allrows = {(r["height"], r["channel"]): r for r in records.calibrated_settings()}
    measured = np.array([allrows[k]["observed"] for k in TARGETS])
    se = np.array([allrows[k]["se"] for k in TARGETS])
    checks = []
    mx, mt = 384, 48
    xx = (2 * np.arange(mx) + 1) / mx - 1
    t = (2 * np.arange(mt) + 1) / mt - 1
    vx = cheb.chebvander(xx, NX - 1)
    vt = cheb.chebvander(t, NT - 1)
    for strip in range(4 * block, 4 * block + 4):
        lo, hi = bounds[strip : strip + 2]
        delays = lo + (hi - lo) * (1 + bt) / 2
        values = np.array([[predict(tab, d) for d in delays] for tab in table])
        coeff = np.einsum("ai,ijr,bj->rab", tx, values, tt)
        mid = vx @ coeff @ vt.T
        pulls = []
        allowances = []
        for i, k in enumerate(TARGETS):
            c = abs(coeff[i])
            derivative = np.sum(
                c * (np.arange(NX)[:, None] ** 2 / mx + np.arange(NT) ** 2 / mt)
            )
            err = allowance(hi - lo, 13 if k[1] == "upper" else 1) + derivative
            pulls.append((abs(mid[i] - measured[i]) - err) / se[i])
            allowances.append(float(err))
        checks.append(
            dict(
                strip=strip,
                delay_s=[lo, hi],
                x_m=[LEFT, 0.0],
                boxes=mx * mt,
                max_error_rad=allowances,
                two_upper_lower=float(np.min(np.maximum(*pulls[:2]))),
                three_lower=float(np.min(np.maximum.reduce(pulls))),
                coefficients=coeff.tolist(),
            )
        )
    evidence(
        "enclosure",
        dict(
            block=block,
            readings=[allrows[k] for k in TARGETS],
            strips=checks,
            arithmetic_allowance_rad=1e-6,
        ),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    run(int(sys.argv[1]))
