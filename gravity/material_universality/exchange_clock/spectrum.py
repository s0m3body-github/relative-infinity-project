"""Determine the three contact populations from a complete finite rest spectrum."""

from fractions import Fraction as F
from itertools import combinations, product


def weights_from_gaps(open_fractions, squared_gap_sums):
    """Inputs are k/K and the sum of all squared gaps relative to the open graph."""
    z1, z2 = open_fractions
    if not 0 < z1 < z2 < 1:
        raise ValueError("Two distinct ordered partial openings are required")
    d1, d2 = (
        (value - z) / (1 - z)
        for value, z in zip(squared_gap_sums, open_fractions, strict=True)
    )
    two = (d1 - d2) / (z2 - z1)
    fixed = d1 + z1 * two
    return [fixed, 1 - fixed - two, two]


def weight_error(open_fractions, absolute_error):
    """Worst-case errors on the inferred squared strengths for two bounded readings."""
    z1, z2 = open_fractions
    if not 0 < z1 < z2 < 1 or absolute_error < 0:
        raise ValueError("Require two distinct openings and a nonnegative error")
    two = absolute_error * (1 / (1 - z1) + 1 / (1 - z2)) / (z2 - z1)
    fixed = absolute_error / (1 - z1) + z1 * two
    return [fixed, fixed + two, two]


def gap_sum(levels):
    return sum((a - b) ** 2 for a, b in combinations(levels, 2))


def dimer_levels(lapse, mass, charge):
    return [
        d * mass * lapse + s * charge * lapse + t * charge
        for d, s, t in product((1, -1), repeat=3)
    ]


def composite_control():
    lapses = (F(4, 5), F(13, 15))
    openings = [n * n for n in lapses]
    # A three-site star with one fixed and one twice-gated link. Its full
    # eigenvalues are 0 and ±sqrt(1+N^4), so the gap sum is rational.
    fixed_square, double_square = F(1), F(1)
    star = [
        (fixed_square + double_square * z * z) / (fixed_square + double_square)
        for z in openings
    ]
    matrix = [[0, 1, 1], [1, 0, 0], [1, 0, 0]]
    rotation = [[0, 0, 0], [0, 0, -1], [0, 1, 0]]
    defect = [[0, -1, 1], [-1, 0, 0], [1, 0, 0]]
    error = max(
        abs(
            defect[i][j]
            - sum(
                rotation[i][k] * matrix[k][j] - matrix[i][k] * rotation[k][j]
                for k in range(3)
            )
        )
        for i, j in product(range(3), repeat=2)
    )
    mass, charge = F(2), F(1, 10)
    levels = dimer_levels(1, mass, charge)
    total = gap_sum(levels)
    hidden = [gap_sum(dimer_levels(n, mass, charge)) / total for n in lapses]
    fixed_weight = charge**2 / (mass**2 + 2 * charge**2)
    return {
        "open_fractions": openings,
        "mixture_squared_rates": star,
        "mixture_slope": 2 * double_square / (fixed_square + double_square),
        "weak_commutator_error": error,
        "mixture_excess_in_squared_rate": [
            y - z for y, z in zip(star, openings, strict=True)
        ],
        "recovered_mixture": weights_from_gaps(openings, star),
        "single_endpoint_weights": weights_from_gaps(openings, openings),
        "hidden_weights": weights_from_gaps(openings, hidden),
        "hidden_expected_weights": [fixed_weight, 1 - fixed_weight, 0],
        "gap_trace_error": total
        - (len(levels) * sum(e * e for e in levels) - sum(levels) ** 2),
        "weights_error_for_1e_minus5": weight_error(openings, F(1, 10**5)),
    }
