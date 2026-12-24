"""Resonant excitation doublets. The time coordinate is accumulated interaction."""

from fractions import Fraction as Q
from functools import lru_cache
from math import cos, pi

from simulator.local import rotation
from simulator.protocols import rung_rate_ratio


def advance(z, y, rotor):
    c, s = rotor
    return c * z - s * y, s * z + c * y


@lru_cache(maxsize=4096)
def doublet(first_cycles, later_cycles, rung, bits=24):
    """Return imbalances with and without the signed exchange quadrature at the cut."""
    rate = rung_rate_ratio(rung, bits)
    first = rotation(first_cycles * rate, bits)
    second = rotation(later_cycles * rate, bits)
    z, y = advance(Q(1), Q(0), first)
    retained, _ = advance(z, y, second)
    erased, _ = advance(z, Q(0), second)
    return float(retained), float(erased)


def reference(first, later, rung):
    w = 2 * pi * rung**0.5
    return cos(w * (first + later)), cos(w * first) * cos(w * later)
