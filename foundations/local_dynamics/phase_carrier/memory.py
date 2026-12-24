"""Enclose the sizes of two single-use phase encodings with rational rotations."""

from fractions import Fraction as Q

from simulator.local import rotation


def certified_sizes(tolerance=Q(1, 1000), bits=42):
    """Use the exact optimum formulas for errors below 0.1. Double precision if needed."""
    if not 0 < tolerance < Q(1, 10) or bits < 2:
        raise ValueError(
            "Positive tolerance below 0.1 and at least two precision bits required"
        )

    def enclosure(m, stochastic, precision):
        c, s = rotation(Q(1, 2 * m), precision)
        error = (1 - c) / 2 if stochastic else s / 2
        radius = Q(1, 2 ** (precision + 1))
        return error - radius, error + radius

    def passes(m, stochastic):
        precision = bits
        while True:
            lo, hi = enclosure(m, stochastic, precision)
            if hi < tolerance:
                return True
            if lo > tolerance:
                return False
            # For this rational tolerance (<1/10), sin(pi/m) and cos(pi/m)
            # cannot give equality for integer m >= 4 (rational-angle theorem).
            precision *= 2

    result = []
    for stochastic in (False, True):
        low, high = 3, 4
        while not passes(high, stochastic):
            low, high = high, 2 * high
        while high - low > 1:
            m = (high + low) // 2
            if passes(m, stochastic):
                high = m
            else:
                low = m
        result.append(
            (
                high,
                enclosure(high - 1, stochastic, bits),
                enclosure(high, stochastic, bits),
            )
        )
    return result
