"""Resolve the normalized, equally coupled port state on either side of a light link."""

from fractions import Fraction as F

from gravity.spherical_collapse.exchange.contacts import squared_collective_rate
from gravity.static_fields.compare_static_gravity import root_bounds


def exact_root(value):
    value = F(value)
    lo, hi = root_bounds(value, value.denominator)
    if lo != hi:
        raise ValueError("These finite examples require a rational square root")
    return lo


def overlap(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def bright(available):
    normalization = exact_root(sum(available))
    return [flag / normalization for flag in available]


def match_to_terminal(state, bright_state):
    """The real Householder reflection taking the local bright mode to port zero."""
    difference = [(int(i == 0) - a) for i, a in enumerate(bright_state)]
    norm = overlap(difference, difference)
    if not norm:
        return list(state)
    weight = 2 * overlap(state, difference) / norm
    return [v - weight * d for v, d in zip(state, difference, strict=True)]


def port_test():
    full = [1] * 225
    inner = [1] * 169 + [0] * 56
    source, receiver = bright(full), bright(inner)
    ratio = exact_root(squared_collective_rate([1], inner))
    raw = overlap(source, receiver)
    decoded = match_to_terminal(source, source)
    routed = match_to_terminal(decoded, receiver)
    returned = match_to_terminal(match_to_terminal(routed, receiver), source)
    # The microscopic star couples the fixed terminal equally to each available port.
    load = [F(x, 15) for x in inner]
    return {
        "ports": len(full),
        "open_ports": sum(inner),
        "clock_ratio": ratio,
        "dark_load": sum(
            (a - ratio * b) ** 2 for a, b in zip(load, receiver, strict=True)
        ),
        "bare_transmission": raw**2,
        "matched_transmission": overlap(routed, receiver) ** 2,
        "round_trip_error": max(
            abs(a - b) for a, b in zip(returned, source, strict=True)
        ),
        "double_gated_ratio": exact_root(squared_collective_rate(inner, inner)),
    }
