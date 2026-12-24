"""Relative intensities for a vector coupling from spin f to spin f+1."""

from fractions import Fraction
from math import comb


def weight(f, m, q):
    """Fraction of symmetric spin configurations in the specified product state."""
    if (
        type(f) is not int
        or f < 0
        or type(m) is not int
        or abs(m) > f
        or type(q) is not int
        or q not in (-1, 0, 1)
    ):
        raise ValueError(
            "Use an integral lower spin, an allowed m and a vector component."
        )
    return Fraction(comb(2 * f, f + m) * comb(2, 1 + q), comb(2 * f + 2, f + m + 1 + q))
