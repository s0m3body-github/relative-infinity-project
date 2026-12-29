"""Sharp record bounds when earlier trials are available to the decoder."""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import fsum, isfinite

TESTS = ("move", "order", "scale")


@lru_cache(None)
def tails(test, sets, states=2, bonus=0):
    """Integer polynomial product. Entry x bounds P(hits >= x), including x=n+1."""
    if (
        (test != "order" and sets % 3)
        or sets <= 0
        or not 1 <= states <= 6
        or not 0 <= bonus <= 100
    ):
        raise ValueError("invalid design")
    chances = {
        "move": [(1, 2)] * (3 * sets),
        "scale": [(1, 3)] * (2 * sets),
        "order": [(min(r, states), r) for r in range(6, 0, -1)] * sets,
    }[test]
    weights, total = [1], 1
    for a, b in chances:
        p = min(Fraction(1), Fraction(a, b) + Fraction(bonus, 100))
        k, d = p.numerator, p.denominator
        weights = [(d - k) * x + k * y for x, y in zip(weights + [0], [0] + weights)]
        total *= d
    if sum(weights) != total:
        raise ArithmeticError("lost probability")
    weights.append(0)
    for i in reversed(range(len(weights) - 1)):
        weights[i] += weights[i + 1]
    return tuple(Fraction(x, total) for x in weights)


def decision(test, sets, people, bonus=0, states=2):
    # Bonferroni over listeners and the three fixed questions.
    t = tails(test, sets, states, bonus)
    return dict(
        assigned=len(t) - 2,
        expectation=float(sum(t[1:]) / (len(t) - 2)),
        threshold=next(i for i, p in enumerate(t) if p <= Fraction(1, 60 * people)),
    )


def readout(x, y, totals, ms):
    """Three hit indicators robust to arbitrary displacements of the four presses."""
    e = ms / 1000
    if len(y) != 3 or any(not isfinite(z) or z <= 2 * e for z in y):
        return False, False, False

    # Treat roundoff within a picosecond of a boundary as a miss.
    def agrees(i, j):
        return (y[i] - y[j]) * (1 if x[i] > x[j] else -1) > 4 * e + 1e-12

    i = min(range(3), key=lambda k: abs(totals[k] - fsum(x)))
    lo = (totals[i] + totals[i - 1]) / 2 if i else 0
    hi = (totals[i] + totals[i + 1]) / 2 if i < 2 else float("inf")
    return (
        agrees(0, 1),
        all(agrees(a, b) for a, b in combinations(range(3), 2)),
        lo + 2 * e + 1e-12 < fsum(y) < hi - 2 * e - 1e-12,
    )
