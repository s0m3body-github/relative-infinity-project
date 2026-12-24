"""Finite state dimensions and calibration-independent population error bounds."""

import json
from fractions import Fraction as Q
from pathlib import Path

from gravity.static_fields.finite_gravity import rational
from simulator.local import pi_interval

from ..finite import evolve
from ..order import determinant_mod


def rank_witness(params, nuclei, dimension):
    drive, field, offset, hyperfine, decay = map(rational, params)
    states = [(Q(2, 3), Q(-1, 3), *(Q(0) for _ in range(6))) for _ in nuclei]
    moments = []
    for _ in range(2 * dimension - 1):
        moments.append(sum(q[0] for q in states) / len(states))
        states = [
            evolve(q, drive, field + n * hyperfine, offset, decay)
            for n, q in zip(nuclei, states)
        ]
    return determinant_mod([moments[i : i + dimension] for i in range(dimension)])


def population_bounds(detuning_mhz, duration_us):
    """Upper bounds for resonance and for its quadratic correction. No fitted inputs."""
    t = rational(duration_us)
    if t < 0:
        raise ValueError("Duration must be nonnegative")
    _, upper = pi_interval(54)
    u = 2 * upper * abs(rational(detuning_mhz)) * t
    return min(Q(1), u**2 / 3), u**4 / 36


def calibrated_params():
    return json.loads(
        (Path(__file__).resolve().parents[1] / "fixture.json").read_text()
    )["reduced_parameters"]


if __name__ == "__main__":
    for offset in ["0", "0.15", "1"]:
        p = calibrated_params()
        p[2] = offset
        print(
            offset,
            [rank_witness(p, (n,), 8) for n in [-1, 0, 1]],
            rank_witness(p, (-1, 0, 1), 24),
        )
