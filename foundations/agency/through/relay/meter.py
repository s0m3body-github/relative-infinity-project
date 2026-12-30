"""One toggle fed by three response words. The baseline has been inverted."""
from fractions import Fraction
from itertools import product

from .word import trace


def read(a, b, c, r, s, width):
    sign = 1
    for word, mask in ((a, r ^ s), (b, r), (c, s)):
        for t in range(width):
            if (mask >> t) & (word >> t) & 1:
                sign = -sign
    return sign


def mean(a, b, c, width, reuse=False):
    m = 1 << width
    if reuse:
        return Fraction(sum(read(a, b, c, r, r, width) for r in range(m)), m)
    return Fraction(sum(read(a, b, c, r, s, width)
                        for r, s in product(range(m), repeat=2)), m*m)


def expectation(group, keep, x=0):
    """Enumerate all actual preparations in a three-command, two-read block."""
    choices = 1 + keep.count(False)
    selected = 0
    triples = [trace(row, x, 2) for row in group]
    for draws in product(triples, repeat=choices):
        a = draws[0][0]
        b = draws[int(not keep[0])][1]
        c = draws[-1][2]
        selected += a == b == c
    return Fraction(selected, len(group)**choices)
