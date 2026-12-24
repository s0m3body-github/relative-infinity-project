"""Detected polarization of an s-to-s dipole pair, using the Perrie apparatus."""

import csv
from fractions import Fraction as F
from math import cos, radians
from pathlib import Path
from typing import NamedTuple

from gravity.static_fields.finite_gravity import rational
from simulator.local import rotation


# Mercury-lamp transmission measurements and the geometrical factor, thesis Eq. 4.6.
OPTICS = (F("0.908"), F("0.0299"), F("0.996"))
TRANSMISSION_ERRORS = (F("0.013"), F("0.0020"))


class Run(NamedTuple):
    run: int
    angle: F | None
    rate: F
    error: F


def runs():
    control, signal = [], []
    with Path(__file__).with_name("perrie_runs.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            open_arms = row["angle_deg"] == "open"
            angle = None if open_arms else F(row["angle_deg"])
            item = Run(
                int(row["run"]),
                angle,
                F(row["rate_per_hour"]),
                F(row["quoted_per_hour"]),
            )
            (control if open_arms else signal).append(item)
    return control, signal


def weighted_mean(data):
    precision = sum(1 / r.error**2 for r in data)
    return sum(r.rate / r.error**2 for r in data) / precision, 1 / precision


def transmission(left_deg, right_deg, optics=OPTICS):
    """Sum both parallel-polarization amplitudes before counting the four analyzer outcomes."""
    t, leak, aperture = optics
    c, s = rotation(rational(left_deg) / 360, 48)
    d, h = rotation(rational(right_deg) / 360, 48)
    joint = F(0)
    for weight_l, lx, ly in [(t, c, s), (leak, -s, c)]:
        for weight_r, rx, ry in [(t, d, h), (leak, -h, d)]:
            joint += weight_l * weight_r * (lx * rx + ly * ry) ** 2 / 2
    unpolarized = (t + leak) ** 2 / 4
    return aperture * joint + (1 - aperture) * unpolarized


def reference(angle, optics=OPTICS):
    """Perrie thesis Eq. 4.6, independent of the two-amplitude projection."""
    t, leak, aperture = map(float, optics)
    return (
        (t + leak) ** 2 + aperture * (t - leak) ** 2 * cos(radians(2 * float(angle)))
    ) / 4
