"""Static joint gravitational and electric work. All lengths are geometrized."""

from fractions import Fraction as F
from math import cos, cosh, log, pi, sin, sinh, sqrt
from quantum.electron_current.field_analysis import solve


def balanced(masses, edges):
    """Exact k=1 state. Node zero has H=1. Edge conductances are positive."""
    masses = list(map(F, masses))
    if any(m < 0 for m in masses):
        raise ValueError("the balanced branch requires nonnegative charges and masses")
    n = len(masses)
    lap = [[F(0)] * n for _ in range(n)]
    links = [(i, j, F(c)) for i, j, c in edges]
    for i, j, c in links:
        if i == j or not 0 <= min(i, j) <= max(i, j) <= n or c <= 0:
            raise ValueError("invalid link")
        for a, b in [(i, j), (j, i)]:
            if a:
                lap[a - 1][a - 1] += c
                if b:
                    lap[a - 1][b - 1] -= c
    solution = solve(lap, [[m] for m in masses])
    h = [F(1)] + [1 + v for v, in solution]
    flux = [c * (h[i] - h[j]) for i, j, c in links]
    # With linear H the two positive terms contribute equally.
    work = sum(m / ruler for m, ruler in zip(masses, h[1:]))
    for (i, j, c), d in zip(links, flux):
        work += (c * (h[i] - h[j]) ** 2 + d * d / c) / (2 * h[i] * h[j])
    return h, flux, work


def link(hi, hj, d, length):
    """Fixed endpoints and flux, k=1. Return minimum work and voltage drop.

    Floating-point evaluation for moderate scales. Root variable is the
    first integral times length squared. The balanced network uses exact
    rationals instead of this numerical evaluation.
    """
    if min(hi, hj, length) <= 0:
        raise ValueError("positive rulers and resistance required")
    if d == 0:
        return log(hi / hj) ** 2 / (2 * length), 0.0
    if abs(hi - hj) == abs(d) * length:
        return d * d * length / (hi * hj), d * length / (hi * hj)

    def shape(v):
        if not v:
            return 1.0, 1.0
        z = sqrt(abs(v))
        if v > 0:
            return cosh(z), sinh(z) / z
        return cos(z), sin(z) / z

    lo, hi_v = -(pi**2), log(hi / hj) ** 2
    for _ in range(80):
        mid = (lo + hi_v) / 2
        c, s = shape(mid)
        if (d * length * s) ** 2 + 2 * hi * hj * c > hi**2 + hj**2:
            hi_v = mid
        else:
            lo = mid
    v = (lo + hi_v) / 2
    voltage = d * length * shape(v)[1] / (hi * hj)
    return v / (2 * length) + d * voltage, voltage
