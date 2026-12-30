"""Persistent responses under a stable controller and complete pair access."""
from fractions import Fraction
from itertools import product

from .cut import run, settings


def histories(row, x, width):
    """Use a bank of binary gates, loading each successive gate on a fixed clock."""
    answers = [0, 0, 0]
    for tick in range(width):
        gate = sum(((word >> tick) & 1) << index for index, word in enumerate(row))
        for index, (i, j) in enumerate(settings(x)):
            answers[index] |= run(i, j, 2, gate, 1)[-1] << tick
    answers[0] ^= (1 << width) - 1
    return tuple(answers)


def trace(row, x, width):
    """Complement the baseline so success means three equal words."""
    a, b, c = (row[2*i+j] for i, j in settings(x))
    return (1 << width) - 1 - a, b, c


def persistent(abc):
    a, b, c = abc
    return int(a == b == c)


def matches(abc):
    a, b, c = abc
    return int(a == b) + int(a == c) + int(b == c)


def bounds(abc):
    return interval(matches(abc), 2)


def interval(mean_matches, alphabet):
    lower = max(0, Fraction(mean_matches - 1, 2))
    return lower, lower if alphabet == 2 else Fraction(mean_matches, 3)


def populations(width):
    """Return lists of equally weighted programs for every setting (00,01,10,11)."""
    m = 1 << width
    if m < 3:
        raise ValueError("need at least three words")
    high, low = [], []
    for a, b, c in product(range(m), repeat=3):
        row = (m-1-a, b, m-1-b, c)
        order = len({a, b, c})
        if order == 2:
            low.extend([row]*(m-2))
        else:
            high.extend([row]*((m-1)*(m-2) if order == 1 else 2))
    return high, low
