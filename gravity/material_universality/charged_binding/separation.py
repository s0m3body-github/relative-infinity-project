"""Certified reversible separation work for two mobile charges in a finite electric field."""

from fractions import Fraction as F
from math import ceil, floor, lcm

from .open_charge import gauge_sector, open_neighbors


def ground_energy(lapse, contact, pinned):
    states = gauge_sector(4, 5)
    if pinned:
        states = [s for s in states if s[:2] == (0, 2)]
    index = {s: i for i, s in enumerate(states)}
    positive_rows = []
    shift = 12
    scale = lcm(2, 5, 7, ((lapse - 1) * contact / lapse).denominator)
    for i, (plus, minus, flux) in enumerate(states):
        diag = (
            F(sum(min(e, 5 - e) ** 2 for e in flux), 2)
            + (lapse - 1) * contact * (plus != minus) / lapse
        )
        neighbors = [(i, (shift - diag) * scale)]
        for direction in (-1, 1):
            loop = tuple((e + direction) % 5 for e in flux)
            neighbors.append((index[plus, minus, loop], F(scale, 7)))
        if not pinned:
            neighbors.extend(
                (index[t], F(scale, 5)) for t in open_neighbors(states[i], 5)
            )
        assert all(w > 0 and w.denominator == 1 for _, w in neighbors)
        positive_rows.append([(j, int(w)) for j, w in neighbors])
    # Positive diagonal and connected graph ensure convergence from this strictly positive vector.
    # Every inspected iterate also gives rigorous bounds independently of the convergence rate.
    vector = [1] * len(states)
    decimal_scale = 10**12
    for step in range(1, 2001):
        updated = [sum(w * vector[j] for j, w in row) for row in positive_rows]
        if step % 10 == 0:
            ratios = [F(a, scale * b) for a, b in zip(updated, vector, strict=True)]
            low = F(floor((shift - max(ratios)) * decimal_scale), decimal_scale)
            high = F(ceil((shift - min(ratios)) * decimal_scale), decimal_scale)
            if high - low <= F(1, 10**10):
                return (low, high), step
        vector = updated
    raise ArithmeticError(
        "Separation-work enclosure did not reach 1e-10 by the stated cap"
    )


def separation_work(contact):
    def normalized_cost(lapse):
        free, n_free = ground_energy(lapse, contact, False)
        held, n_held = ground_energy(lapse, contact, True)
        return (held[0] - free[1], held[1] - free[0]), (n_free, n_held)

    high, steps_high = normalized_cost(F(1))
    low, steps_low = normalized_cost(F(4, 5))
    return {
        "upper_height": high,
        "lower_height": low,
        "normalized_change": (low[0] - high[1], low[1] - high[0]),
        "iterations_upper_mobile_pinned": steps_high,
        "iterations_lower_mobile_pinned": steps_low,
    }
