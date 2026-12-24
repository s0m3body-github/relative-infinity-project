"""Outward rational bounds for the synthetic three-reading reconstruction."""

from fractions import Fraction as F
from math import ceil, floor
from gravity.static_fields.compare_static_gravity import root_bounds


def outward(lo, hi, n=10**16):
    return F(floor(lo * n), n), F(ceil(hi * n), n)


def series(q, arcsine, count=64):
    """Bound 2 asin(sqrt(q)) or 2 atanh(sqrt(q)).

    Consecutive positive terms have ratio <= q. Retain the whole geometric
    tail in the upper endpoint. No floating point transcendental calls.
    """
    assert 0 < q < 1
    term, total = F(1), F(0)
    for i in range(count):
        total += term
        term *= q * F(2 * i + 1, 2 * i + 3)
        if arcsine:
            term *= F(2 * i + 1, 2 * i + 2)
    lo, hi = root_bounds(q, 10**18)
    return outward(2 * lo * total, 2 * hi * (total + term / (1 - q)))


def angle(h):
    """b, asinh b and atan b for rational h."""
    b = root_bounds(1 / h**2 - 1, 10**18)
    return b, series((1 - h) / (1 + h), False), series((1 - h) / 2, True)


def optical(data, u, i):
    b, hyperbolic, circular = data
    return b[i] + 2 * u * hyperbolic[i] + u**2 * circular[i]


def product(r, h):
    u = (1 - r) / (r - h)
    data = angle(h)
    factor = 2 * u * h**3 / ((1 + u) * (1 + u * h) ** 2)
    return [factor * data[0][i] * optical(data, u, i) for i in (0, 1)]


def enclosure():
    """Contain every finite single-pair solution for the specified input box."""
    r0, r1 = F(".849999"), F(".850001")
    t0, t1 = F("7.979324616213599"), F("7.979344616213599")
    a0, a1 = F(".01340122645746511"), F(".01340142645746511")
    # Prove these two outer brackets. P rises in h and falls in r.
    h0, h1 = F(".24999"), F(".25001")
    assert product(r0, h0)[1] < a0 * t0
    assert product(r1, h1)[0] > a1 * t1
    u0, u1 = (1 - r1) / (r1 - h0), (1 - r0) / (r0 - h1)
    left, right = angle(h1), angle(h0)
    s0 = t0 * (1 + u0) / (2 * optical(right, u1, 1))
    s1 = t1 * (1 + u1) / (2 * optical(left, u0, 0))
    return {
        key: outward(*pair, n=10**9)
        for key, pair in dict(
            h=(h0, h1), u=(u0, u1), b=(left[0][0], right[0][1]), s=(s0, s1)
        ).items()
    }
