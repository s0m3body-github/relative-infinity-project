"""Exact norm-preserving events. The clock input is accumulated local phase."""

from fractions import Fraction as Q
from functools import lru_cache

from gravity.field_equations.hajduch import pi_bounds
from gravity.orbits.finite_free_fall import atan_small
from gravity.static_fields.finite_gravity import rational
from quantum.electron_current.hajduch_electron_current import (
    IMAG,
    ONE,
    mul,
    phase,
    rotate_bond,
)

ZERO = (Q(0), Q(0))
QUARTERS = (ONE, IMAG, (Q(-1), Q(0)), (Q(0), Q(-1)))


@lru_cache(maxsize=32)
def pi_interval(bits):
    return pi_bounds(1 << (bits + 8))


def rotation(turns, bits=32):
    """Rational unit vector within 2**(-bits) radians of the specified rotation."""
    if not isinstance(bits, int) or bits < 1:
        raise ValueError("bits must be a positive integer")
    return _rotation(rational(turns) % 1, bits)


@lru_cache(maxsize=256)
def _rotation(turns, bits):
    quarters = round(4 * turns)
    rest = turns - Q(quarters, 4)
    base = QUARTERS[quarters % 4]
    if not rest:
        return base
    lo_pi, hi_pi = pi_interval(bits)
    target_lo, target_hi = abs(rest) * lo_pi, abs(rest) * hi_pi
    lo, hi = Q(0), Q(1, 2)
    for _ in range(bits + 4):
        mid = (lo + hi) / 2
        a, b = atan_small(mid, 1 << (bits + 8))
        if 2 * max(b - target_lo, target_hi - a) <= Q(1, 1 << bits):
            return mul(base, phase(mid if rest > 0 else -mid))
        if b < target_lo:
            lo = mid
        else:
            hi = mid
    raise ArithmeticError("Failed to enclose requested rotation")


def exchange(state, source, receiver, population_cycles, bits=32):
    """Mix two configurations in place; return signed probability transferred."""
    if source == receiver or not (
        0 <= source < len(state) and 0 <= receiver < len(state)
    ):
        raise ValueError("Choose two distinct configurations within the state")
    angle = rotation(rational(population_cycles) / 2, bits)
    return rotate_bond(state, source, receiver, ONE, angle)


def phase_shift(state, site, turns, bits=32):
    """Accumulate a phase relative to a physical drive or reference."""
    if not 0 <= site < len(state):
        raise ValueError("Configuration index outside the state")
    state[site] = mul(state[site], rotation(turns, bits))
