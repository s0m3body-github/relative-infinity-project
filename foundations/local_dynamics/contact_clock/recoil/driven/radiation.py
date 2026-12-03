"""Outgoing tensor field from the same compact source, including finite light transit."""

import itertools
from fractions import Fraction as Q
from functools import lru_cache

from gravity.static_fields.finite_gravity import rational

from .source import START, WIDTH, A, cumulative, polynomial_integral, profile


def far_record(arm, tidal_contact=0):
    """Read the whole outgoing pulse broadside, in units of its aligned arm response."""
    x, y = map(rational, arm)
    if x * x + y * y != 1:
        raise ValueError("Use a unit direction transverse to the observer's ray")
    # TT projection of the x-directed material flux onto both free optical arms.
    projection = ((x * x - y * y) - (y * y - x * x)) / 2

    def emitted(u):
        return 2 * (cumulative(u) - cumulative(u - A)) + tidal_contact * A**3 * profile(
            u, 2
        )

    cuts = sorted({Q(0), START, START + WIDTH, START + A, START + A + WIDTH, Q(2)})
    area = sum(
        polynomial_integral(emitted, a, b, 9) for a, b in itertools.pairwise(cuts)
    )
    return projection * area / (2 * A)


def news(u, mu, tidal_contact=0):
    mu = rational(mu)
    if abs(mu) > 1:
        raise ValueError("Direction cosine must be in [-1,1]")
    return (
        2 * profile(u)
        - (1 + mu) * profile(u - A * (1 - mu))
        - (1 - mu) * profile(u - A * (1 + mu))
        + (1 - mu * mu) * tidal_contact * A**3 * profile(u, 3)
    )


@lru_cache(maxsize=512)
def correlation(delay, derivative=0):
    if delay >= WIDTH:
        return Q(0)
    return polynomial_integral(
        lambda u: profile(u - delay) * profile(u, derivative),
        START + delay,
        START + WIDTH,
        16 - derivative,
    )


@lru_cache(maxsize=8)
def flux(tidal_contact=0):
    eta = rational(tidal_contact)
    norm = correlation(Q(0))
    third_norm = (
        polynomial_integral(lambda u: profile(u, 3) ** 2, START, START + WIDTH, 10)
        if eta
        else 0
    )

    def square(mu):
        p, m = 1 + mu, 1 - mu
        left, right = A * m, A * p
        value = (4 + p * p + m * m) * norm - 4 * (
            p * correlation(left) + m * correlation(right)
        )
        value += 2 * p * m * correlation(right - left)
        if eta:
            s = eta * A**3 * p * m
            value += s * s * third_norm - 2 * s * (
                p * correlation(left, 3) + m * correlation(right, 3)
            )
        return value

    knots = (Q(0), 1 - WIDTH / A, WIDTH / (2 * A), Q(1))

    def angular(power):
        return sum(
            polynomial_integral(lambda m: m**power * square(m), a, b, 20 + power)
            for a, b in itertools.pairwise(knots)
        )

    return angular(0), angular(1) / 2
