"""Finite estimators for a complete fixed-clock, signed ytterbium phase block."""

from fractions import Fraction as F

PHASES = (60, -60, 180, 90, -90)
WEIGHTS = {
    1: (F(2, 3), F(2, 3), F(-1, 3), F(0), F(0)),
    2: (F(4, 3), F(4, 3), F(1, 3), F(-1), F(-1)),
}


def combine(values, degree):
    return sum(w * values[p] for w, p in zip(WEIGHTS[degree], PHASES))


def schedule():
    """Equal-duration integrations with each setting centred at the block midpoint."""
    half = [(r, p) for p in PHASES for r in ("A", "B")]
    return half + half[::-1]


def raw_sign(a, b, thermal01, thermal12):
    if min(thermal01, thermal12) <= 0:
        raise ValueError("Both signed thermal references must be positive")
    return F("1.083") * a * thermal01 - b * thermal12
