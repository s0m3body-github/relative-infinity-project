"""Finite rational enclosure of every four-cell mass on the calibrated branch."""

from fractions import Fraction as F
from functools import lru_cache
from gravity.static_fields.compare_static_gravity import root_bounds


@lru_cache(maxsize=16384)
def radicals(t):
    s = 1 + t / 4
    z = (s - 4) / (2 * s - 4)
    root = lambda val: root_bounds(val, 10**18)
    return (
        s,
        z,
        4 * z**3 - 3 * z,
        root(1 - z * z),
        root(t * s),
        root(t * (3 * s - 8)),
        root(t),
    )


def terms(lo, hi):
    s, z, c, y, r, v, _ = radicals(lo)
    S, Z, C, Y, R, V, _ = radicals(hi)
    # z and sqrt(1-z²) increase, cos(delta) decreases on this interval.
    U = (
        (lo / 2 + 1) * y[0] * (1 - 4 * z * z) / R[1],
        (hi / 2 + 1) * Y[1] * (1 - 4 * Z * Z) / r[0],
    )
    J = (
        6 * r[0] * (1 - c) / ((2 * S - 4) ** 2 * Y[1]),
        6 * R[1] * (1 - C) / ((2 * s - 4) ** 2 * y[0]),
    )
    H = ((3 * lo / 2 - 5) / (3 * V[1]), (3 * hi / 2 - 5) / (3 * v[0]))
    return U, J, H


@lru_cache(maxsize=4)
def certificate(boxes=512):
    if type(boxes) is not int or boxes < 1:
        raise ValueError("The number of enclosing intervals must be a positive integer")
    t0 = F(33, 4)
    U, J, H = terms(t0, t0)
    lam = (U[0] - J[1]) / H[1], (U[1] - J[0]) / H[0]
    assert lam[0] > 0
    worst = F(0)
    for j in range(boxes):
        lo, hi = 8 + F(2 * j, boxes), 8 + F(2 * (j + 1), boxes)
        U, J, H = terms(lo, hi)
        residual = -U[1] + J[0] + lam[0] * H[0]
        if residual < 0:
            worst = max(worst, -residual * radicals(hi)[-1][1] / (4 * F(333, 106)))
    # Continuous empty-to-loaded solutions cannot cross either endpoint
    # at a positive mass: R(t,mu) increases strictly in mu.
    for t in (F(8), F(10)):
        U, J, H = terms(t, t)
        assert -U[1] + J[0] + lam[0] * H[0] > 0
    upper = F(-(-worst * 10**6 // 1), 10**6)
    return dict(
        boxes=boxes,
        mass_upper=str(upper),
        lambda_low=str(lam[0]),
        lambda_high=str(lam[1]),
    )
