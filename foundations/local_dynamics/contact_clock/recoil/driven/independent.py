"""Numerical audit of the analytic clock using unsimplified retarded mass and stress integrals."""

from functools import lru_cache
from itertools import pairwise
from math import sqrt

from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
from scipy.special import betainc

from .contact import HALF_WIDTH, RESPONSE
from .source import START, WIDTH, A

a, start, width = map(float, (A, START, WIDTH))


def power(t):
    s = (t - start) / width
    return 630 / width * (s * (1 - s)) ** 4 if 0 < s < 1 else 0.0


def state(t):
    s = max(0.0, min(1.0, (t - start) / width))
    f = betainc(5, 5, s)
    return f, (t - start) * f - width * 0.5 * betainc(6, 5, s)


@lru_cache(maxsize=12)
def points(order):
    x, w = leggauss(order)
    return tuple(zip(x, w))


def integral(fn, lo, hi, order):
    if hi <= lo:
        return 0.0
    return (
        (hi - lo)
        / 2
        * sum(w * fn((hi + lo) / 2 + (hi - lo) * x / 2) for x, w in points(order))
    )


def potentials(t, y, eps, order, elastic=False):
    r0 = sqrt(a * a + y * y)

    def cone(tau):
        _, h = state(tau)
        x = a + eps * h
        return tau + x + sqrt(x * x + y * y) - t

    tau = brentq(cone, -5.0, t, xtol=1e-14)
    j, h = state(tau)
    x = a + eps * h
    r = sqrt(x * x + y * y)
    v = eps * j / (1 + eps * j)
    den = r + v * x
    photon = integral(
        lambda b: power(b) / (t - b), max(tau, start), min(t - y, start + width), order
    )
    end = j / den - (h * (x + a) / (r + r0) + j * x / (1 + eps * j)) / (r0 * den)
    density = 2 * (-state(t - y)[0] / y + photon + end)
    stress = 2 * (photon + eps * j * j / ((1 + eps * j) * den))
    if elastic:
        if eps:
            raise ValueError("The elastic check covers its leading recoil coefficient")
        back = integral(
            lambda b: power(b) / (t - b - 2 * a),
            max(t - y - 2 * a, start),
            min(tau, start + width),
            order,
        )
        density += (
            (state(t - y)[0] + state(t - y - 2 * a)[0]) / y - 2 * j / r0 + back - photon
        )
        stress += back - photon
    return density, density + stress


def audit(eps=0.0, order=20, offset=0.00001, elastic=False):
    def breakpoints(y):
        return (
            ([v + y + 2 * a for v in (start, start + width)] if elastic else [])
            + [v + y for v in (start, start + width)]
            + [
                v + (x := a + eps * state(v)[1]) + sqrt(y * y + x * x)
                for v in (start, start + width)
            ]
        )

    arrivals = sorted({0.0, 2.0, *breakpoints(1.0)})
    reflected = [1.0, 2.0]
    for label in (start, start + width):
        if elastic:
            reflected.append((3 - label - 2 * a) / 2)
        reflected.append((3 - label) / 2)
        x = a + eps * state(label)[1]
        k = 3 - label - x
        reflected.append((k * k - x * x) / (2 * k))

    def pieces(fn, cuts):
        return sum(integral(fn, lo, hi, order) for lo, hi in pairwise(sorted(cuts)))

    light = 2 * pieces(
        lambda y: potentials(3 - y, y, eps, order, elastic)[0], reflected
    )
    clock = -pieces(lambda t: potentials(t, 1.0, eps, order, elastic)[1], arrivals)

    def integrated_motion(y):
        cuts = sorted({0.0, 2.0, *breakpoints(y)})
        return pieces(
            lambda t: (2 - t) * potentials(t, y, eps, order, elastic)[1], cuts
        )

    motion = -(integrated_motion(1 + offset) - integrated_motion(1 - offset)) / (
        2 * offset
    )
    return {
        "light": light,
        "clock": clock,
        "endpoint": motion,
        "return": light + clock + motion,
    }


def reservoir_audit(order=20, offset=0.00001):
    """Direct retarded sum over the three reservoirs and the varying link traction."""
    b, strength = float(HALF_WIDTH), float(RESPONSE)

    def second(t):
        s = (t - start) / width
        if not 0 < s < 1:
            return 0.0
        return (
            630
            / width**3
            * (s * (1 - s)) ** 2
            * (12 * (1 - s) ** 2 - 32 * s * (1 - s) + 12 * s**2)
        )

    def density(t, y):
        r = sqrt(b * b + y * y)
        return 2 * strength / b**2 * (power(t - b - r) / r - power(t - b - y) / y)

    def active(t, y):
        cuts = [0.0, b]
        for edge in (start, start + width):
            radius = t - b - edge
            if y < radius < sqrt(y * y + b * b):
                cuts.append(sqrt((radius - y) * (radius + y)))

        def segment(x):
            r = sqrt(x * x + y * y)
            return 2 * strength / b**2 * (b - x) * second(t - b - r) / r

        cuts.sort()
        return density(t, y) + sum(
            integral(segment, lo, hi, order) for lo, hi in pairwise(cuts)
        )

    def temporal(y, moment):
        cuts = sorted(
            {
                0.0,
                2.0,
                *(
                    b + edge + sqrt(x * x + y * y)
                    for edge in (start, start + width)
                    for x in (0.0, b)
                ),
            }
        )
        return sum(
            integral(lambda t: (2 - t) ** moment * active(t, y), lo, hi, order)
            for lo, hi in pairwise(cuts)
        )

    cuts = [1.0, 2.0]
    for edge in (start, start + width):
        k = 3 - b - edge
        cuts.extend((k / 2, (k * k - b * b) / (2 * k)))
    cuts.sort()
    light = 2 * sum(
        integral(lambda y: density(3 - y, y), lo, hi, order)
        for lo, hi in pairwise(cuts)
    )
    clock = -temporal(1.0, 0)
    endpoint = -(temporal(1.0 + offset, 1) - temporal(1.0 - offset, 1)) / (2 * offset)
    return {
        "light": light,
        "clock": clock,
        "endpoint": endpoint,
        "return": light + clock + endpoint,
    }


if __name__ == "__main__":
    for eps in (0.0, 1e-9, 1e-4):
        print(eps, audit(eps))
    print("elastic", audit(elastic=True))
    print("three-reservoir change", reservoir_audit())
