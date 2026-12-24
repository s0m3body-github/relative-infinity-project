"""Finite rest-spin transport and polar-orbit geodetic drift, mas per Julian year."""

from fractions import Fraction as F
from math import pi, sqrt

from gravity.orbits.finite_free_fall import atan_small

GM = F("398600.435507")  # km³/s², DE440
C = F("299792.458")  # km/s
R = F("6378.1363")  # km
J2 = F("0.00108263")
YEAR = 31557600
ANGLE = 180 * 3600000
PERIOD = F("97.65")  # minutes, Shestople et al. 2015
MEAN_AXIS = F("7018.0")  # km, Li et al. 2007 Fig. 4


def cross(a, b):
    return tuple(
        a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
        for i in range(3)
    )


def cayley(spin, half_angle):
    u = tuple(map(F, half_angle))
    h = cross(u, spin)
    j = cross(u, h)
    factor = 2 / (1 + sum(a * a for a in u))
    return tuple(x + factor * (a + b) for x, a, b in zip(spin, h, j))


def circular_rate(radius, gamma=1, extra=0):
    """Spherical approximation at a physical circular radius in km."""
    r = float(radius)
    return (
        -(float(gamma) + 0.5 + float(extra))
        * float(GM)
        / (r * float(C) ** 2)
        * sqrt(float(GM) / r**3)
        * YEAR
        * ANGLE
        / pi
    )


def cube_bounds(x, scale):
    """Enclose the positive real cube root to one grid unit in finitely many bisections."""
    if x <= 0 or scale < 1:
        raise ValueError("Positive radicand and scale required")
    lo = 0
    hi = scale * max(1, 1 + x.numerator // x.denominator)
    s = x * scale**3
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**3 <= s:
            lo = mid
        else:
            hi = mid
    return F(lo, scale), F(lo if lo**3 == s else hi, scale)


def period_bounds(period=PERIOD, gamma=F(1), extra=F(0), scale=10**24):
    """Arithmetic enclosure for the first-order J2, circular polar, measured-period model."""
    t = 60 * F(period)
    if t <= 0:
        raise ValueError("Expected positive orbital period")
    a, b = atan_small(F(1, 5), scale), atan_small(F(1, 239), scale)
    pl, pu = 16 * a[0] - 4 * b[1], 16 * a[1] - 4 * b[0]
    rl = cube_bounds(GM * (t / (2 * pu)) ** 2, scale)[0]
    ru = cube_bounds(GM * (t / (2 * pl)) ** 2, scale)[1]
    if rl <= R:
        raise ValueError("Expected an exterior orbit")
    # At fixed period the spherical factor is GM/rK × 2pi/T, and pi cancels in mas.
    factor = -(F(gamma) + F(1, 2) + F(extra)) * 2 * GM * YEAR * ANGLE / (C * C * t)
    factors = (1 - J2 * (R / rl) ** 2 / 2, 1 - J2 * (R / ru) ** 2 / 2)
    endpoints = [factor * j / r for j in factors for r in (rl, ru)]
    return min(endpoints), max(endpoints)


def rate(period=PERIOD, gamma=F(1), extra=F(0)):
    lo, hi = period_bounds(period, gamma, extra)
    return float((lo + hi) / 2)


def axis_estimates(axis=MEAN_AXIS):
    """First-order alternatives at the published short-period mean semimajor axis."""
    j = J2 * (R / axis) ** 2
    base = circular_rate(axis)
    return {
        "spherical": base,
        "J2_if_mean_radius": base * float(1 - 9 * j / 8),
        "J2_if_mean_osculating_axis": base * float(1 - 3 * j),
        "inferred_mean_radius_km": float(axis * (1 + 3 * j / 4)),
    }
