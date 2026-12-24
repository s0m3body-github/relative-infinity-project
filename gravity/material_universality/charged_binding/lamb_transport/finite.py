"""Isolated radial eigenvalue remainder for finite strength in the reduced Coulomb model."""

from fractions import Fraction as F
from functools import lru_cache

from gravity.static_fields.finite_gravity import rational

from ..dynamics import short_range
from ..hydrogen_continuum.records import ION_HZ


@lru_cache
def variance(level, rates, weights):
    w = sum(c * short_range(level, 1 / b) for b, c in zip(rates, weights, strict=True))
    second = sum(
        c * d * short_range(level, 1 / (b + t))
        for b, c in zip(rates, weights, strict=True)
        for t, d in zip(rates, weights, strict=True)
    )
    return second - w * w


def energy_remainder(level, strength, profile):
    """Absolute error of linearized level energy in reduced Hartrees, fixed orbital l."""
    strength = rational(strength)
    n, ell = level
    if n < 1 or not 0 <= ell < n:
        raise ValueError("A bound hydrogenic radial level is required")
    gap = (F(1, n * n) - F(1, (n + 1) ** 2)) / 2
    rates, weights = tuple(profile["inverse_ranges"]), tuple(profile["weights"])
    separation = gap - 2 * abs(strength) * sum(map(abs, weights))
    if separation <= 0:
        raise ValueError("The norm estimate does not isolate this radial eigenvalue")
    return strength**2 * variance(level, rates, weights) / separation


def line_remainder_khz(strength, profile):
    # The same ground binding frequency as in the project's linear response scale.
    return (2 * ION_HZ / 1000) * sum(
        energy_remainder(level, strength, profile) for level in ((2, 0), (2, 1))
    )


@lru_cache
def ground_curvature():
    """Lower and upper bounds on <b,A^-1 b> for the six-term potential in 1S."""
    from math import factorial
    from quantum.electron_current.field_analysis import solve
    from ..rydberg_transport.response import blind_tests

    profile = blind_tests()[1]
    rates, weights = profile["inverse_ranges"], profile["weights"]
    w = -profile["threshold"] / 2

    # Terms are (decay rate, constant, coefficient of r) multiplying the 1S orbital.
    def inner(left, right):
        result = F(0)
        for t, a, b in left:
            for v, c, d in right:
                for j, k in enumerate((a * c, a * d + b * c, b * d)):
                    result += 4 * factorial(j + 2) * k / (2 + t + v) ** (j + 3)
        return result

    source = [(t, c, 0) for t, c in zip(rates, weights, strict=True)] + [(F(0), -w, 0)]
    trial, action = [], []
    midpoints = [(a + b) / 2 for a, b in zip(rates, rates[1:])]
    for t in (F(1, 2), F(1), *rates, *midpoints):
        trial.append([(t, F(1), t)])
        action.append([(t, 3 * t**2 / 2, -(t**2) * (1 + t / 2))])
    gram = [[inner(a, b) for b in action] for a in action]
    rhs = [inner(a, source) for a in action]
    coefficients = [x for x, in solve(gram, [[v] for v in rhs])]

    def combine(basis):
        return [
            (t, c * a, c * b)
            for c, ((t, a, b),) in zip(coefficients, basis, strict=True)
        ]

    chi, applied = combine(trial), combine(action)
    # Projection of chi along 1S drops out of both inner products.
    lower = 2 * inner(source, chi) - inner(chi, applied)
    residual = inner(source, source) - sum(
        c * r for c, r in zip(coefficients, rhs, strict=True)
    )
    assert residual >= 0
    return lower, lower + residual / F(3, 8)


def ground_remainder(strength):
    strength = rational(strength)
    fraction = 1 - 2 * abs(strength) / F(3, 8)
    if fraction <= 0:
        raise ValueError("The perturbation bound does not isolate the ground state")
    return strength**2 * ground_curvature()[1] / fraction
