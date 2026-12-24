"""Two flight times through one caesium microwave cavity, in Crowley et al. Fig. 5."""

import csv
from fractions import Fraction as Q
from math import pi, sin, sqrt
from typing import NamedTuple

from gravity.static_fields.compare_static_gravity import root_bounds
from simulator import energy_path

from .coupling import DATA

SOURCE = "https://doi.org/10.1063/1.1771501"
# Table I in nW, RF-network/atom inference and the conventional meter.
FIRST_PEAK_NW = {32: (Q("4.35"), Q("4.16")), 45: (Q("13.56"), Q("12.94"))}


class Reading(NamedTuple):
    height: int
    root_power: Q  # sqrt(microwatts), Fig. 5a
    fraction: Q
    time_root_power: Q  # ms sqrt(microwatts), Fig. 5b


def readings():
    with (DATA / "fountain.csv").open() as f:
        return [
            Reading(
                int(r["height_cm"]),
                Q(int(r["power_axis_px"]) - 109, 1233),
                Q(239 - int(r["fraction_axis_px"]), 224),
                Q((int(r["time_power_axis_px"]) - 109) * 8, 541),
            )
            for r in csv.DictReader(f)
        ]


def transit_times(rows):
    """Panel b uses the same metered powers multiplied by the laboratory transit time."""
    times = {}
    for height in FIRST_PEAK_NW:
        groups = [r for r in rows if r.height == height]
        xx = sum(r.root_power**2 for r in groups)
        xy = sum(r.root_power * r.time_root_power for r in groups)
        times[height] = xy / xx
    return times


def transit_bounds(rows, height):
    """Pixel sensitivity at fixed printed axis scales, 1.5 pixels per displacement."""
    dx, dy = Q(3, 2 * 1233), Q(12, 541)
    group = [r for r in rows if r.height == height]
    return (
        max((r.time_root_power - dy) / (r.root_power + dx) for r in group),
        min((r.time_root_power + dy) / (r.root_power - dx) for r in group),
    )


def power_curves(rows, times):
    """Only the first peak of the 32 cm launch fixes the coupling."""
    ref_power = FIRST_PEAK_NW[32][1] / 1000
    lo, hi = root_bounds(ref_power, 10**18)
    root_ref = (lo + hi) / 2
    for r in rows:
        # J in cycles per ms, with first inversion at J*t = 1/4.
        j = r.root_power / (4 * times[32] * root_ref)
        state = energy_path.propagate(([1, 0], [0, 0]), j, times[r.height], bits=44)
        elapsed = times[r.height] / times[32]
        relative_power = float(r.root_power**2 / ref_power)
        standard = sin(pi * float(elapsed) * sqrt(relative_power) / 2) ** 2
        power_linear = sin(pi * float(elapsed) * relative_power / 2) ** 2
        yield float(state.probability(1)), standard, power_linear
