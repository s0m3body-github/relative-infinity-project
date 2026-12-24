"""Outgoing transverse mode of the nearest-plaquette Maxwell action with a centred drift."""

from math import acos, cos, pi, sin


def photon(q):
    """Comoving frequency in units c/h."""
    return 2 * abs(sin(q / 2))


def network(q, inflow):
    return photon(q) - inflow * sin(q)


def speed(q, inflow):
    """Outward group velocity in units c for a positive wave number."""
    if not 0 < q <= pi:
        raise ValueError("Select the positive-wave-number sheet.")
    return cos(q / 2) - inflow * cos(q)


def outgoing(frequency, inflow):
    """The unique positive-velocity, positive-q root for 0 < network frequency < 2."""
    if not 0 < frequency < 2 or inflow < 0:
        raise ValueError(
            "Use an inward or zero drift and a frequency inside the common band."
        )
    low = 2 * acos(1 / inflow) if inflow > 1 else 0
    high = pi
    for _ in range(60):
        middle = (low + high) / 2
        if network(middle, inflow) < frequency:
            low = middle
        else:
            high = middle
    return (low + high) / 2
