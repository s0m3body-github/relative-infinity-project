"""First-order local hydrogen work in reduced Hartrees per unit solar potential/c²."""

from fractions import Fraction as F
from functools import lru_cache

from gravity.quantum_exchange.hydrogen_source.atom import moment, radial
from gravity.static_fields.compare_static_gravity import root_bounds
from quantum.electron_current.field_analysis import solve

from ..dynamics import short_range
from ..hydrogen_height.response import (
    blind_profile,
    common_numerator,
    hyperfine_parts,
    normalized_null,
    product,
)

LEVELS = ((1, 0), (2, 0), (6, 1), (8, 2))
UPPER_TRANSFER = (F(3, 4), F(-2, 7), F(15, 28))


def observations(shifts, common=F(0)):
    one, two, six, eight = shifts
    return [
        common + F(8, 3) * (two - one),
        common + 9 * (six - two),
        common + F(128, 15) * (eight - two),
    ], common - 2 * one


def exponential_observations(q):
    return observations([short_range(level, 1 / F(q)) for level in LEVELS])


def upper_transfer(optical, six, eight):
    estimate = sum(a * b for a, b in zip(UPPER_TRANSFER, optical, strict=True))
    return estimate, F(18, 7) * six - F(32, 7) * eight


def upper_weights(n, m):
    """Coefficients of the two measured 1S-to-upper energies in a threshold estimate."""
    if not 2 < n < m:
        raise ValueError("Both different upper levels must lie above 2S")
    return F(-n * n, m * m - n * n), F(m * m, m * m - n * n)


def circular_bound(n, q):
    """Sharp exponential-envelope expectation for the circular state l=n-1."""
    if n < 1 or q <= 0:
        raise ValueError("Require a positive principal number and decay rate")
    return (1 + n * F(q) / 2) ** (-2 * n - 1)


@lru_cache
def one_sign_transfers(d_weight=F(2, 3)):
    """Coefficient bounds on two ratios at q=2+x, x>=0, with positive denominators."""
    if not 0 <= d_weight <= 1:
        raise ValueError("The mixture of the two measured upper lines must be convex")
    powers = {n: 2 * n + 1 for n, _ in LEVELS}
    polynomials = [common_numerator(level, powers) for level in LEVELS]
    forecast, threshold = [], []
    for column in zip(*polynomials, strict=True):
        (o, p, d), ion = observations(column)
        if not any((o, p, d, ion)):
            continue
        mixed = (1 - d_weight) * p + d_weight * d
        assert p - o > 0 and mixed - o > 0
        forecast.append((d - o) / (p - o))
        threshold.append((ion - o) / (mixed - o))
    return {
        "forecast": [min(forecast), max(forecast)],
        "threshold": [min(threshold), max(threshold)],
        "positive_coefficients": len(threshold),
    }


@lru_cache(maxsize=1)
def blind_tests():
    old = blind_profile()

    def profile(ranges, weights):
        readings = [exponential_observations(b) for b in ranges]
        parts = [hyperfine_parts(b) for b in ranges]

        def weighted(values):
            return sum(c * y for c, y in zip(weights, values, strict=True))

        return {
            "inverse_ranges": ranges,
            "weights": weights,
            "responses": [weighted(o[i] for o, _ in readings) for i in range(3)],
            "threshold": weighted(t for _, t in readings),
            "hyperfine": [
                weighted(p[0] for p in parts),
                weighted(j * p[1] for j, p in enumerate(parts, 2)),
            ],
        }

    ranges = [2 * F(3, 2) ** i - 2 for i in range(2, 8)]
    columns = []
    for j, b in enumerate(ranges, 2):
        o, _ = exponential_observations(b)
        p = hyperfine_parts(b)
        columns.append(o + [p[0], j * p[1]])
    weights = normalized_null([list(row) for row in zip(*columns, strict=True)])
    return profile(old["inverse_ranges"], old["weights"]), profile(ranges, weights)


@lru_cache
def envelopes(q):
    """Optimize a Cauchy–Schwarz bound over three clock weights with unit sum."""
    q = F(q)
    if q <= 0:
        raise ValueError("A decaying radial envelope is required")
    orbitals = [radial(level) for level in LEVELS]
    squares = [product(p, p) for p, _ in orbitals]
    gram = [
        [
            ni
            * nj
            * moment(
                squares[i], squares[j], 2, q + F(2, LEVELS[i][0]) + F(2, LEVELS[j][0])
            )
            for j, (_, nj) in enumerate(orbitals)
        ]
        for i, (_, ni) in enumerate(orbitals)
    ]

    def dot(left, right):
        return sum(
            a * g * b
            for a, row in zip(left, gram, strict=True)
            for g, b in zip(row, right, strict=True)
        )

    # Kernel for I-O, and for P-O and D-O, in the four radial probability densities.
    basis = [observations([F(i == j) for j in range(4)]) for i in range(4)]
    offset = [target - o[0] for o, target in basis]
    directions = [[o[j] - o[0] for o, _ in basis] for j in (1, 2)]
    normal = [[dot(a, b) for b in directions] for a in directions]
    (p,), (d,) = solve(normal, [[dot(a, offset)] for a in directions])
    residual = [v - p * a - d * b for v, a, b in zip(offset, *directions, strict=True)]
    squared = 2 * dot(residual, residual) / q**3
    lower, upper = root_bounds(squared, 10**18)
    simple = F(18, 7) * short_range(LEVELS[2], 1 / q) + F(32, 7) * short_range(
        LEVELS[3], 1 / q
    )
    return {
        "weights": [1 - p - d, p, d],
        "squared": squared,
        "lower": lower,
        "upper": upper,
        "upper_states_only_bound": simple,
    }
