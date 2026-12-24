"""A single-port injection, two lossy monitored ends and a finite readout at 100 Rs."""

import argparse
import csv
from fractions import Fraction as F
from math import ceil, factorial, floor, isqrt
from pathlib import Path

import numpy as np

from gravity.spherical_collapse.collapse import DETECTOR
from gravity.spherical_collapse.exterior.interval import I
from gravity.static_fields.finite_gravity import rational

from .clocks import ClockGrid
from .records import columns, pair

AMPLITUDE = 1 << 33
COEFFICIENT = 1 << 26
DEGREE = 15
SLOTS = 4096


def local_signal(density, first, window=140, *, launch="point", detector="point"):
    first = rational(first)
    if (
        not F(1, 3) < first < 1
        or not isinstance(density, int)
        or density < 2
        or window <= 0
    ):
        raise ValueError(
            "Use an exposed three-bank launch site and a positive detection window."
        )
    links = ceil((DETECTOR - first) * density)
    h = (DETECTOR - first) / links
    parity = {"point": 0, "even": 1, "odd": -1}
    if launch not in parity or detector not in parity:
        raise ValueError("Select point, even or odd material contacts.")
    if parity[launch] and first + h >= 1:
        raise ValueError(
            "The complete initial excitation must fit below one source radius."
        )
    dt = h / 2
    steps = ceil(rational(window) / dt)
    weights = []
    for j in range(links):
        mid = first + (j + F(1, 2)) * h
        count = round(SLOTS / mid)
        load = I(F(count, SLOTS)).sqrt()
        bond = (-1 - load) / 4  # dt times the signed hopping / (2h)
        coeff = floor(bond.low * COEFFICIENT)
        assert abs(bond.high - F(coeff, COEFFICIENT)) < F(2, COEFFICIENT)
        weights.append(coeff)
    assert 4 * max(map(abs, weights)) < 3 * COEFFICIENT
    weights = np.array(weights, dtype=np.int64)
    size = links + 1
    rounding = F(
        3 * DEGREE * (isqrt(size) + 1) + (8 if parity[detector] else 4), AMPLITUDE
    )
    tail = F(3, 2) ** (DEGREE + 1) / factorial(DEGREE + 1)
    error = steps * (2 * (tail + F(4, COEFFICIENT)) + rounding)
    initial_norm_squared = 1 + abs(parity[launch])
    assert error < 2 - I(initial_norm_squared).sqrt().high
    state = np.zeros(size, dtype=np.int64)
    state[0] = AMPLITUDE
    state[1] = parity[launch] * AMPLITUDE
    detected = returned = 0
    for _ in range(steps):
        term = state
        accum = state.copy()
        for k in range(1, DEGREE + 1):
            nxt = np.zeros_like(state)
            nxt[1:] = weights * term[:-1]
            nxt[:-1] -= weights * term[1:]
            divisor = COEFFICIENT * k
            term = (nxt + divisor // 2) // divisor
            accum += term
        # Both endpoints tap into a fresh record. Exact rotation amplitudes are 3/5 and 4/5.
        returned += ((4 * int(accum[0]) + 2) // 5) ** 2
        accum[0] = (3 * accum[0] + 2) // 5
        if parity[detector]:
            # Rotate only the normalized even/odd component into a fresh matching dimer.
            sign = parity[detector]
            component = int(accum[-1]) + sign * int(accum[-2])
            recorded = (2 * component + 2) // 5
            detected += 2 * recorded**2
            correction = (component + 2) // 5
            accum[-1] -= correction
            accum[-2] -= sign * correction
        else:
            detected += ((4 * int(accum[-1]) + 2) // 5) ** 2
            accum[-1] = (3 * accum[-1] + 2) // 5
        state = accum
    surviving = sum(int(v) ** 2 for v in state)

    def bounded(weight):
        norm = I(F(weight, AMPLITUDE**2)).sqrt()
        return (
            I(max(0, norm.low - error) ** 2, (norm.high + error) ** 2)
            / initial_norm_squared
        )

    return {
        "links": links,
        "steps": steps,
        "elapsed": dt * steps,
        "detected": bounded(detected),
        "returned": bounded(returned),
        "remaining": bounded(surviving),
        "final_norm": bounded(surviving + returned + detected),
        "amplitude_error": error,
    }


def reproduce(path):
    grid = ClockGrid(384)
    with path.open("w", newline="") as fp:
        t = csv.writer(fp)
        t.writerow(
            [
                "emission_tick",
                "first_exterior_site_Rs",
                "cells_per_Rs",
                "links_to_receiver",
                "tap_intervals",
                "network_time_since_emission",
                *columns(
                    "probability_detected_at_100",
                    "probability_at_inner_tap",
                    "probability_still_in_chain",
                    "joint_norm_squared",
                ),
            ]
        )
        for tick in (196000, 197000, 198000):
            radius = grid.pulse(tick).radius
            first = F(ceil(10**6 * radius.high), 10**6)
            for resolution in (4, 8, 16, 32) if tick == 196000 else (8, 16):
                r = local_signal(resolution, first)
                assert r["final_norm"].contains(1) and r["detected"].low > 0
                t.writerow(
                    [
                        tick,
                        first,
                        resolution,
                        r["links"],
                        r["steps"],
                        r["elapsed"],
                        *pair(r["detected"]),
                        *pair(r["returned"]),
                        *pair(r["remaining"]),
                        *pair(r["final_norm"]),
                    ]
                )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    reproduce(parser.parse_args().out)
