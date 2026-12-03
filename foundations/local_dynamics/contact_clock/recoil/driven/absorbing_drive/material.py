"""Passive sheet in a vacuum gap. Energies are fractions of the transmitted energy per side."""

import json
from dataclasses import dataclass
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path

from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational

from ..contact import HALF_WIDTH
from ..source import A

PROTOCOL = Path(__file__).with_name("protocol.json")
INPUT = json.loads(PROTOCOL.read_text())
START, STOP = map(Q, INPUT["source_window_T"])
WIDTH = STOP - START
assert (Q(INPUT["sheet_half_spacing_L"]), Q(INPUT["end_half_spacing_L"])) == (
    HALF_WIDTH,
    A,
)


@dataclass(frozen=True)
class Envelope:
    alpha: int
    beta: int

    def rate(self, time):
        x = (rational(time) - START) / WIDTH
        if not 0 < x < 1:
            return Q(0)
        n = self.alpha + self.beta - 1
        return (
            n
            * comb(n - 1, self.alpha - 1)
            * x ** (self.alpha - 1)
            * (1 - x) ** (self.beta - 1)
            / WIDTH
        )

    def cumulative(self, time):
        x = max(Q(0), min(Q(1), (rational(time) - START) / WIDTH))
        n = self.alpha + self.beta - 1
        return sum(
            comb(n, k) * x**k * (1 - x) ** (n - k) for k in range(self.alpha, n + 1)
        )

    def unit_moment(self, power):
        n = self.alpha + self.beta - 1
        return Q(
            factorial(self.alpha - 1 + power) * factorial(n),
            factorial(self.alpha - 1) * factorial(n + power),
        )

    def cumulative_time(self, time):
        weighted = Envelope(self.alpha + 1, self.beta)
        return START * self.cumulative(time) + WIDTH * self.unit_moment(
            1
        ) * weighted.cumulative(time)

    def moment(self, power):
        return sum(
            comb(power, k) * START ** (power - k) * WIDTH**k * self.unit_moment(k)
            for k in range(power + 1)
        )


CONTROL = Envelope(*INPUT["reference_beta"])
FORECAST = Envelope(*INPUT["forecast_beta"])


@dataclass(frozen=True)
class Ports:
    absorbed: Q
    reflected: Q

    @property
    def incident(self):
        return 1 + self.absorbed + self.reflected

    @classmethod
    def from_powers(cls, transmission, reflection):
        t, r = map(rational, (transmission, reflection))
        if not 0 < t <= 1 or not 0 <= r <= 1 - t:
            raise ValueError(
                "Passive optical powers require positive transmission and nonnegative absorption."
            )
        return cls((1 - t - r) / t, r / t)


def sheet(transmission):
    """Midpoint of a length-2e-24 conductance enclosure from amplitude continuity."""
    t = rational(transmission)
    if not 0 < t <= 1:
        raise ValueError("A passive transmitting sheet requires 0 < T <= 1.")
    lo, hi = root_bounds(1 / t, 10**24)
    g = lo + hi - 2
    return Ports(g, g * g / 4)


def ledger(time, pulse, ports):
    t = rational(time)
    emitted, hit, end, back = (
        pulse.cumulative(t - d) for d in (0, HALF_WIDTH, A, 2 * HALF_WIDTH)
    )
    absorbed, reflected = ports.absorbed, ports.reflected
    outward = ports.incident * (emitted - hit) + hit - end
    inward = reflected * (hit - back)
    sheet_work = absorbed * hit
    sheet_kick = (absorbed + 2 * reflected) * hit
    center_work = -ports.incident * emitted + reflected * back
    face_reaction = -ports.incident * emitted - reflected * back
    return {
        "central_energy_change_both_sides": 2 * center_work,
        "central_light_recaptured_per_side": reflected * back,
        "stored_each_sheet": sheet_work,
        "each_outer_mass_energy": end,
        "outward_light_each_side": outward,
        "inward_light_each_side": inward,
        "positive_sheet_momentum": sheet_kick,
        "positive_end_momentum": end,
        "positive_face_reaction": face_reaction,
        "energy_sum": 2 * (center_work + sheet_work + end + outward + inward),
        "one_side_momentum_sum": face_reaction + sheet_kick + end + outward - inward,
    }
