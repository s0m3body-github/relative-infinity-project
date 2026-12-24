"""Recoil-reversed phase of three ballistic rubidium clouds in a tabulated axial field."""

import csv
from bisect import bisect_left, bisect_right
from dataclasses import dataclass
from fractions import Fraction
from math import fsum, isfinite, sqrt
from pathlib import Path
from statistics import mean

from gravity.quantum_exchange import bridge
from gravity.tungsten_phase.apparatus import HBAR, K, RECOIL_MASS, gauss4

DATA = Path(__file__).with_name("data")
RECOIL_SPEED = HBAR * K / RECOIL_MASS


class Profile:
    """Linear acceleration between knots. The positive potential has derivative az."""

    def __init__(self, heights, values):
        self.z, self.a = tuple(heights), tuple(values)
        if (
            len(self.z) < 2
            or len(self.z) != len(self.a)
            or not all(isfinite(x) for x in (*self.z, *self.a))
            or any(right <= left for left, right in zip(self.z, self.z[1:]))
        ):
            raise ValueError(
                "A profile needs increasing finite heights and matching accelerations"
            )
        self.slopes = [
            (b - a) / (r - l)
            for l, r, a, b in zip(self.z, self.z[1:], self.a, self.a[1:])
        ]
        self.integrals = [0.0]
        for l, r, a, b in zip(self.z, self.z[1:], self.a, self.a[1:]):
            self.integrals.append(self.integrals[-1] + (r - l) * (a + b) / 2)

    def _index(self, z):
        if not self.z[0] <= z <= self.z[-1]:
            raise ValueError(f"Trajectory at {z} m leaves the tabulated field")
        return min(bisect_right(self.z, z) - 1, len(self.z) - 2)

    def acceleration(self, z):
        i = self._index(z)
        return self.a[i] + (z - self.z[i]) * self.slopes[i]

    def primitive(self, z):
        i = self._index(z)
        dz = z - self.z[i]
        return self.integrals[i] + dz * (self.a[i] + dz * self.slopes[i] / 2)

    def mean_acceleration(self, left, right):
        if left == right:
            return self.acceleration(left)
        lo, hi = sorted((left, right))
        knots = (lo, *self.z[bisect_right(self.z, lo) : bisect_left(self.z, hi)], hi)
        values = tuple(self.acceleration(z) for z in knots)
        return fsum(
            (r - l) * (a + b) / 2
            for l, r, a, b in zip(knots, knots[1:], values, values[1:])
        ) / (hi - lo)


@dataclass(frozen=True)
class Pulses:
    lower_apex: float
    spacing: float = 0.3098
    period: float = 0.160
    apex_after_middle: float = -0.005
    fall_g: float = 9.80492


def published_inputs():
    with (DATA / "field.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    field = Profile(
        [float(r["z_m"]) for r in rows],
        [float(r["az_micro_m_s2"]) * 1e-6 for r in rows],
    )
    with (DATA / "cloud_marks.csv").open(newline="") as stream:
        tops = [float(r["top_m"]) for r in csv.DictReader(stream)]
    spacing = 0.3098
    return field, Pulses(mean(z - i * spacing for i, z in enumerate(tops)), spacing)


def arm_samples(field, apex, pulses):
    """Split at each crossing of a field knot so the phase integrands are quartic in time."""
    T, g = pulses.period, pulses.fall_g
    if T <= 0 or g <= 0:
        raise ValueError(
            "Pulse interval and terrestrial fall acceleration must be positive"
        )
    ta = T + pulses.apex_after_middle
    for sign in (-1, 1):
        v = sign * RECOIL_SPEED
        for start, end, arms in (
            (0, T, ((1, 0), (0, 0))),
            (T, 2 * T, ((0, T), (1, -T))),
        ):
            cuts = {start, end}
            for slope, offset in arms:
                vertex_t = ta + v * slope / g
                vertex_z = apex + v * (slope * ta + offset) + (v * slope) ** 2 / (2 * g)
                for knot in field.z[: bisect_left(field.z, vertex_z)]:
                    dt = sqrt(2 * (vertex_z - knot) / g)
                    for crossing in (vertex_t - dt, vertex_t + dt):
                        if start < crossing < end:
                            cuts.add(crossing)
            cuts = sorted(cuts)
            for left, right in zip(cuts, cuts[1:]):
                for t, w in gauss4(left, right, 1):
                    base = apex - g * (t - ta) ** 2 / 2
                    yield (
                        w / 2,
                        sign,
                        min(t, 2 * T - t),
                        base + v * min(t, T),
                        base + v * max(0, t - T),
                    )


def potential_phase(field, apex, pulses):
    mass = float(bridge.source_mass(Fraction(str(RECOIL_MASS)) * bridge.C**2))
    return (
        mass
        / HBAR
        * fsum(
            w * sign * (field.primitive(a) - field.primitive(b))
            for w, sign, _, a, b in arm_samples(field, apex, pulses)
        )
    )


def force_phase(field, apex, pulses):
    return K * fsum(
        w * triangle * field.mean_acceleration(a, b)
        for w, _, triangle, a, b in arm_samples(field, apex, pulses)
    )


def adjacent_phases(field, pulses, read):
    a, b, c = [
        read(field, pulses.lower_apex + i * pulses.spacing, pulses) for i in range(3)
    ]
    return b - a, c - b
