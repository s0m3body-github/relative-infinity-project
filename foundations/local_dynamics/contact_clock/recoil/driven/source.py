"""Finite two-packet drive in units of one empty arm light time, c=1."""

from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial

from gravity.static_fields.finite_gravity import rational

A = Q(7, 24)
START = Q(1, 8)
WIDTH = Q(1, 4)
CENTER = START + WIDTH / 2


def profile(t, derivative=0):
    """Beta(5,5) rate per outgoing beam. Its first three derivatives are continuous."""
    s = (rational(t) - START) / WIDTH
    if not 0 <= s <= 1:
        return Q(0)
    return (
        630
        * sum(
            (-1) ** j
            * comb(4, j)
            * factorial(4 + j)
            // factorial(4 + j - derivative)
            * s ** (4 + j - derivative)
            for j in range(5)
            if 4 + j >= derivative
        )
        / WIDTH ** (derivative + 1)
    )


def cumulative(t):
    s = max(Q(0), min(Q(1), (rational(t) - START) / WIDTH))
    return 630 * sum((-1) ** j * comb(4, j) * s ** (5 + j) / (5 + j) for j in range(5))


def cumulative_moment(t, power):
    s = max(Q(0), min(Q(1), (rational(t) - START) / WIDTH))
    return 630 * sum(
        comb(power, k)
        * START ** (power - k)
        * WIDTH**k
        * (-1) ** j
        * comb(4, j)
        * s ** (5 + j + k)
        / (5 + j + k)
        for k in range(power + 1)
        for j in range(5)
    )


@lru_cache(maxsize=256)
def moment(power, origin=0):
    """Emission-time moment using the finite beta integral B(5+k,5)/B(5,5)."""
    return sum(
        comb(power, k)
        * (START - origin) ** (power - k)
        * WIDTH**k
        * Q(factorial(k + 4) * factorial(9), factorial(4) * factorial(k + 9))
        for k in range(power + 1)
    )


def ledger(time, cut):
    t, cut = map(rational, (time, cut))
    if not 0 < cut < A:
        raise ValueError(
            "The material cut must lie between central emitter and absorber"
        )
    launched = cumulative(t)
    through = cumulative(t - cut)
    arrived = cumulative(t - A)
    traveling = launched - arrived
    return {
        "body_plus": arrived,
        "body_minus": -arrived,
        "field_plus": traveling,
        "field_minus": -traveling,
        "emitted_per_side": launched,
        "crossed_plus": through,
        "between_cut_and_body": through - arrived,
        "drive_energy": -2 * launched,
        "drive_net_momentum": Q(0),
        "energy_change": 2 * (arrived + traveling - launched),
    }


@lru_cache(maxsize=48)
def integral_weights(degree):
    """Rational interpolatory quadrature, exact for the declared polynomial degree."""
    nodes = [Q(i, degree) for i in range(degree + 1)]
    weights = []
    for j, x in enumerate(nodes):
        coefficients = [Q(1)]
        for k, y in enumerate(nodes):
            if k == j:
                continue
            updated = [Q(0)] * (len(coefficients) + 1)
            for i, v in enumerate(coefficients):
                updated[i] -= y * v / (x - y)
                updated[i + 1] += v / (x - y)
            coefficients = updated
        weights.append(sum(v / (i + 1) for i, v in enumerate(coefficients)))
    return tuple(zip(nodes, weights))


def polynomial_integral(function, low, high, degree):
    if low == high:
        return Q(0)
    return (high - low) * sum(
        w * function(low + (high - low) * s) for s, w in integral_weights(degree)
    )
