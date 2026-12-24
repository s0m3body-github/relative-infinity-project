"""Finite positive rational orientations sufficient for angular work through degree four."""

from fractions import Fraction as F
from functools import lru_cache


@lru_cache
def circle():
    seeds = ((F(1), F(0)), (F(3, 5), F(4, 5)), (F(5, 13), F(12, 13)))
    cosine4 = [2 * (x * x - y * y) ** 2 - 1 for x, y in seeds]
    result = []
    for i, (x, y) in enumerate(seeds):
        a, b = [t for j, t in enumerate(cosine4) if j != i]
        weight = (F(1, 2) + a * b) / ((cosine4[i] - a) * (cosine4[i] - b))
        orbit = {
            (sx * p, sy * q)
            for p, q in ((x, y), (y, x))
            for sx in (-1, 1)
            for sy in (-1, 1)
        }
        result.extend((p, q, weight / len(orbit)) for p, q in sorted(orbit))
    return tuple(result)


@lru_cache
def tilts():
    coords = [
        (F(0), F(1)),
        (F(7, 25), F(24, 25)),
        (F(3, 5), F(4, 5)),
        (F(4, 5), F(3, 5)),
        (F(24, 25), F(7, 25)),
    ]
    result = []
    for i, (z, s) in enumerate(coords):
        coeff = [F(1)]
        for j, (other, _) in enumerate(coords):
            if i == j:
                continue
            updated = [F(0)] * (len(coeff) + 1)
            for k, c in enumerate(coeff):
                updated[k] -= c * other**2 / (z * z - other**2)
                updated[k + 1] += c / (z * z - other**2)
            coeff = updated
        weight = sum(c / (2 * k + 1) for k, c in enumerate(coeff))
        signs = (1, -1) if z else (1,)
        result.extend((sign * z, s, weight / len(signs)) for sign in signs)
    return tuple(result)


def ring_readout(degree, cosine, sine):
    """Direct finite work of a zonal harmonic measured on a ring, with rational orientations."""
    from gravity.static_fields.finite_gravity import rational

    u, s = map(rational, (cosine, sine))
    if u == 1 or u * u + s * s != 1 or not 1 <= degree <= 4:
        raise ValueError("Supply a finite unit-angle pair and degree 1 through 4")

    def legendre(x):
        a, b = 1, x
        for ell in range(2, degree + 1):
            a, b = b, ((2 * ell - 1) * x * b - (ell - 1) * a) / ell
        return b

    work = F(0)
    for z, beta, wz in tilts():
        at_center = legendre(z)
        for azimuth, _, w in circle():
            at_contact = legendre(u * z - s * beta * azimuth)
            work += (
                wz * w * ((at_contact - at_center) ** 2 / (1 - u) - 2 * at_center**2)
            )
    return work
