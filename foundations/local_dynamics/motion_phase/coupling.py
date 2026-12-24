"""Caesium microwave coupling and the four-step site correlation."""

import csv
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path

from gravity.static_fields.compare_static_gravity import root_bounds
from simulator import energy_path

from .angular import weight

DATA = Path(__file__).with_name("data")
FAIR_SECONDS = Q("0.0000045")  # Independently calibrated with Rabi oscillations.
WALK_HOPPING_HZ = 1 / (8 * FAIR_SECONDS)
MU_B_OVER_H = Q("13996244917.1")
G_J = Q("2.002540261")
G_I = Q("-0.00039885395")


def moment_hz_per_tesla():
    """Bounds for the walk transition and a linearly polarized peak field."""
    # A transverse linear field puts half its intensity in the selected helicity.
    walk_to_clock = weight(3, 3, 1) / (2 * weight(3, 0, 0))
    lower, upper = root_bounds(walk_to_clock, 10**18)
    factor = MU_B_OVER_H * (G_J - G_I) / 2
    return factor * lower, factor * upper


def hopping_hz(peak_tesla):
    """Bounds on |V_RWA|/h for the resonant transverse linear field."""
    if not isinstance(peak_tesla, (int, Q)) or peak_tesla < 0:
        raise ValueError("Supply a nonnegative rational field amplitude in tesla.")
    lo, hi = moment_hz_per_tesla()
    return lo * peak_tesla / 2, hi * peak_tesla / 2


def read_walk():
    with (DATA / "robens.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    for i, row in enumerate(rows):
        # Six nominal tick positions, printed as multiples of pi/6.
        angle = Q(i, 6)
        assert abs(Q(row["angle_pi"]) - angle) < Q(1, 10**14)
        yield angle, 2 * angle * FAIR_SECONDS, row


def correlation_from_field(peak_tesla, seconds, bits=48):
    """Conditional prediction for a specified linearly polarized local field."""
    lo, hi = hopping_hz(peak_tesla)
    value, err = walk_correlation((lo + hi) / 2, seconds, bits)
    # Each of four unitaries shifts by at most 2*pi*dt*delta_J in norm.
    # Two norm-one expectations enter K, each with two sides of the state.
    return value, err + 32 * Q(22, 7) * abs(seconds) * (hi - lo) / 2


def walk_correlation(hopping, seconds, bits=48):
    """Apply the shared cavity exchange at each site and keep both intermediate outcomes."""
    gate = energy_path.propagate(([1, 0], [0, 0]), hopping, seconds, bits=bits)
    c = Q(gate.real[0], gate.denominator)
    s = Q(-gate.imag[1], gate.denominator)

    def final_q(histories):
        for _ in range(3):
            advanced = []
            for history in histories:
                sites = defaultdict(int)
                for (x, spin), a in history.items():
                    sites[x - 1, 0] += (s if spin else c) * a
                    sites[x + 1, 1] += (c if spin else -s) * a
                advanced.append(sites)
            histories = advanced
        return sum(
            (1 if x > 0 else -1) * a**2
            for history in histories
            for (x, _), a in history.items()
        )

    left = {(-1, 0): c}
    right = {(1, 1): -s}
    value = 1 + final_q([left, right]) - final_q([left | right])
    # Each pulse differs from its unitary by at most observable_error/2 in
    # operator norm. The four compositions act on both sides of the density
    # matrix; dephasing at the first step contracts the trace norm.
    error = 2 * ((1 + gate.observable_error / 2) ** 8 - 1)
    return value, error
