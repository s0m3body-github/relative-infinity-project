"""Published hydrogen lifetimes and the common-scale repair under their quoted errors."""

import csv
from fractions import Fraction
from pathlib import Path
from typing import NamedTuple

from . import atom
from gravity.static_fields.finite_gravity import rational


class Lifetime(NamedTuple):
    campaign: str
    level: tuple[int, int]
    observed: Fraction
    error: Fraction
    doi: str

    @property
    def setting(self):
        n, l = self.level
        return f"{self.campaign} {n}{'spdf'[l]}"


def read_lifetimes():
    with Path(__file__).with_name("lifetimes.csv").open(
        newline="", encoding="utf-8"
    ) as stream:
        return [
            Lifetime(
                row["campaign"],
                (int(row["n"]), int(row["l"])),
                Fraction(row["lifetime_ns"]),
                Fraction(row["quoted_ns"]),
                row["doi"],
            )
            for row in csv.DictReader(stream)
        ]


class ScaleFit(NamedTuple):
    lower: Fraction
    upper: Fraction
    min_errors: Fraction
    lower_setting: str
    upper_setting: str


def common_scale(data, tolerance=2):
    """Intersect the allowed lifetime scales and find the smallest compatible error multiple."""
    tolerance = rational(tolerance)
    if tolerance < 0:
        raise ValueError("The quoted-error multiplier must be nonnegative.")
    normalized = []
    for row in data:
        if row.observed <= 0 or row.error <= 0:
            raise ValueError("A lifetime and its quoted error must both be positive.")
        lifetime = atom.lifetime_ns(row.level, "current")
        normalized.append((row.setting, row.observed / lifetime, row.error / lifetime))
    if not normalized:
        raise ValueError("Use at least one measured state.")
    lower = max(center - tolerance * width for _, center, width in normalized)
    upper = min(center + tolerance * width for _, center, width in normalized)
    min_errors, first, second = max(
        ((center_a - center_b) / (width_a + width_b), name_a, name_b)
        for name_a, center_a, width_a in normalized
        for name_b, center_b, width_b in normalized
    )
    return ScaleFit(max(Fraction(0), lower), upper, min_errors, first, second)
