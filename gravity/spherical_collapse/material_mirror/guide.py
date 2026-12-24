"""Retarded Green matrix of a finite radial section with two outgoing uniform leads."""

from functools import lru_cache
from math import lcm

import numpy as np
from scipy.linalg import solve_banded

from gravity.spherical_collapse.exchange.contacts import vacuum_loads


@lru_cache(maxsize=8)
def shell_counts(n, slots):
    """Solve the exterior shell balance and read its occupancy on a finite common register."""
    first, last = 15 * n - 9, 16 * n + 9
    loads = vacuum_loads(first, last, 10 * n)
    if slots == "exact":
        slots = lcm(*(p.denominator for p in loads))
    if not isinstance(slots, int) or slots < 1:
        raise ValueError(
            "Use a positive register size or the exact common denominator."
        )
    counts = tuple(round(slots * p) for p in loads)
    return first, slots, counts


def projected_green(radii, speed, frequency, contacts):
    h = (radii[-1] - radii[0]) / (len(radii) - 1)
    velocities = speed((radii[1:] + radii[:-1]) / 2)
    hopping = velocities / (2 * h)
    ab = np.zeros((3, len(radii)), dtype=complex)
    ab[0, 1:] = 1j * hopping
    ab[2, :-1] = -1j * hopping
    ab[1] = frequency
    # Each constant semi-infinite tail is eliminated exactly at its end bond.
    edge = speed(np.array([radii[0] - h / 2, radii[-1] + h / 2])) / h
    discr = frequency**2 - edge**2
    root = np.where(
        discr < 0,
        1j * np.sqrt(np.maximum(-discr, 0)),
        np.sign(frequency) * np.sqrt(np.maximum(discr, 0)),
    )
    ab[1, [0, -1]] -= (frequency - root) / 2
    field = solve_banded((1, 1), ab, contacts, overwrite_ab=True, check_finite=False)
    return contacts.conj().T @ field
