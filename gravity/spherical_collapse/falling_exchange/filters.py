"""Sharp preparation bound for positive-velocity momenta in a uniform overtilted rail."""

from fractions import Fraction as F
from functools import cache
from math import comb

from gravity.field_equations.hajduch import pi_bounds
from gravity.spherical_collapse.exterior.interval import I

pi_low, pi_high = pi_bounds(10**35)
INV_PI = I(1 / pi_high, 1 / pi_low)


def _entry(d):
    if not d:
        return I(F(1, 2))
    sine = (0, 1, 0, -1)[d % 4]
    return -sine * INV_PI / d


def binomial_weight(sites):
    if sites < 1:
        raise ValueError("Supply at least one preparation site.")
    m = sites - 1
    return I(F(1, 2)) + sum(
        (
            2 * F(comb(2 * m, m - d), comb(2 * m, m)) * _entry(d)
            for d in range(1, sites)
        ),
        I(0),
    )


def _above(matrix, shift):
    """Exact LDL test of positive definiteness at a rational spectral threshold."""
    a = [row.copy() for row in matrix]
    for i in range(len(a)):
        a[i][i] -= shift
    for i in range(len(a)):
        pivot = a[i][i]
        if pivot <= 0:
            return False
        for j in range(i + 1, len(a)):
            factor = a[j][i] / pivot
            for k in range(i + 1, j + 1):
                a[j][k] -= factor * a[k][i]
    return True


@cache
def minimum_fast_weight(sites):
    if not isinstance(sites, int) or sites < 1:
        raise ValueError("Supply a positive number of adjacent launch sites.")
    if sites == 1:
        return I(F(1, 2))
    vals = [_entry(d) for d in range(sites)]
    # Work with a fixed rational approximation. A uniform row-sum bound
    # covers the eigenvalue shift from rounding all off-diagonal entries.
    coeff = [F(round(10**20 * v.low), 10**20) for v in vals]
    error = 2 * sum(
        max(abs(v.low - c), abs(v.high - c))
        for v, c in zip(vals[1:], coeff[1:], strict=True)
    )
    matrix = [[coeff[abs(i - j)] for j in range(sites)] for i in range(sites)]
    lo, hi = F(0) - error, F(1, 2) + error
    for _ in range(50):
        mid = (lo + hi) / 2
        if _above(matrix, mid):
            lo = mid
        else:
            hi = mid
    return I(max(0, lo - error), hi + error)
