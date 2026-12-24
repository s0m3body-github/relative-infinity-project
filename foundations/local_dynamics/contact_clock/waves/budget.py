"""Finite record of the returning clock phase on a fixed gate and fixed source axes."""

from fractions import Fraction as Q

from gravity.static_fields.finite_gravity import rational


def gate_moments(intervals):
    """Integrals of q(s)*(2-s)/2 over [0,2] and q(s)*(1-s)/2 over [0,1]."""
    start = full = early = Q(0)
    for duration, contrast in intervals:
        duration, contrast = map(rational, (duration, contrast))
        if duration <= 0 or abs(contrast) > 1:
            raise ValueError("Use positive intervals and an admissible source contrast")
        end = start + duration
        full += contrast * duration * (4 - start - end) / 4
        if start < 1:
            stop = min(end, 1)
            early += contrast * (stop - start) * (2 - start - stop) / 4
        start = end
    if start != 2:
        raise ValueError("The fixed gate spans two one-way arm times")
    return full, early


def port_gate(intervals, reflection):
    r = rational(reflection)
    if not -1 < r <= 1:
        raise ValueError("Use a port with finite steady state")
    full, early = gate_moments(intervals)
    return r * full + (1 - r * r) * early


def encode(moment):
    value = rational(moment)
    if abs(value) > 1:
        raise ValueError("The normalized moment must lie in [-1,1]")
    return min(63, (32 * (1 + value)) // 1)


def decode(index):
    if type(index) is not int or not 0 <= index < 64:
        raise ValueError("Use an integer six-bit field")
    return Q(2 * index - 63, 64)
