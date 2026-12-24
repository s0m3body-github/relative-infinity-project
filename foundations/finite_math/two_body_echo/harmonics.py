"""Finite force harmonics and an all-phase error bound for the ideal surveyed sinusoidal drive."""

from fractions import Fraction as F
from functools import lru_cache

from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational


@lru_cache
def geometry(mean, amplitude):
    d, a = map(rational, (mean, amplitude))
    if not 0 < a < d:
        raise ValueError(
            "The nominal sinusoid must have strictly positive minimum separation"
        )
    # Refine if a small valid separation would round the lower root to zero.
    scale = 10**18
    while True:
        lo, hi = root_bounds(d * d - a * a, scale)
        if lo > 0 and a < d + lo:
            return lo, hi, a / (d + hi), a / (d + lo)
        scale *= 10


def tail(mean, amplitude, strength, n):
    d, a, k = map(rational, (mean, amplitude, strength))
    if not isinstance(n, int) or n < 0 or k <= 0:
        raise ValueError("Require a nonnegative order and a positive force coefficient")
    lo, hi, q0, q1 = geometry(d, a)

    def bound(q, numerator_root, denominator_root):
        total = (d + (n + 1) * numerator_root) / (1 - q) + numerator_root * q / (
            1 - q
        ) ** 2
        return 2 * k * q ** (n + 1) * total / denominator_root**3

    return bound(q0, lo, hi), bound(q1, hi, lo)


def order_for(mean, amplitude, strength, tolerance):
    tolerance = rational(tolerance)
    if tolerance <= 0:
        raise ValueError("A positive force tolerance is required")
    n = 0
    while tail(mean, amplitude, strength, n)[1] > tolerance:
        n += 1
    return n


def force_sum(mean, amplitude, strength, distance, n):
    d, a, k, r = map(rational, (mean, amplitude, strength, distance))
    if not isinstance(n, int) or n < 0 or k <= 0 or not d - a <= r <= d + a:
        raise ValueError(
            "Require positive coupling and a distance inside the surveyed drive excursion"
        )
    lo, hi, q0, q1 = geometry(d, a)
    x = (r - d) / a
    left, right = k * d / hi**3, k * d / lo**3
    prev, current = F(1), x
    for j in range(1, n + 1):
        a0 = 2 * k * q0**j * (d + j * lo) / hi**3
        a1 = 2 * k * q1**j * (d + j * hi) / lo**3
        scale = (-1) ** j * current
        left += min(scale * a0, scale * a1)
        right += max(scale * a0, scale * a1)
        prev, current = current, 2 * x * current - prev
    return left, right
