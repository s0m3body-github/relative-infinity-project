"""Finite two-rail Ramsey clock in the exposed vacuum of the collapsing source."""

import argparse
import csv
from fractions import Fraction as F
from functools import cache
from pathlib import Path

import numpy as np
from scipy.sparse import bmat, diags, eye
from scipy.sparse.linalg import expm_multiply

from gravity.spherical_collapse.exterior.interval import I, advance

from .transport import X0, surface_state

R0 = F(11, 10)
DURATION = F(11, 50)
GAP = 1


@cache
def ray():
    start = surface_state(I(1 / R0 - X0).sqrt())

    def rhs(r, p, clock):
        u = 1 / r.sqrt()
        rate = 1 / (1 + p * p).sqrt()
        return p * rate - u, -u * p / (2 * r), rate

    return advance(rhs, (I(R0), start.momentum, I(0)), DURATION, 64)


def propagate(divisions, mass):
    if divisions % 20 or divisions < 80 or mass <= 0:
        raise ValueError(
            "Use a resolved positive-mass clock and a multiple of 20 spatial cells."
        )
    radius = np.arange(9 * divisions // 20, 33 * divisions // 20 + 1) / divisions
    mid = (radius[:-1] + radius[1:]) / 2
    drift = 1 / np.sqrt(mid)
    p = float(surface_state(I(1 / R0 - X0).sqrt()).momentum.low)
    gamma = np.sqrt(1 + p * p)
    x = (radius - float(R0)) / 0.065
    envelope = np.maximum(0, 1 - x * x) ** 4 * np.exp(
        1j * mass * p * (radius - float(R0))
    )
    spin = np.sqrt([(1 + p / gamma) / 2, (1 - p / gamma) / 2])
    initial = np.r_[spin[0] * envelope, spin[1] * envelope]
    initial /= np.linalg.norm(initial)
    size = len(radius)
    inside = radius < 1

    def probability(vec, mask):
        return np.sum(np.abs(vec.reshape(2, -1)[:, mask]) ** 2)

    def generator(rail):
        bond = (rail - drift) * divisions / 2
        return diags((bond, -bond), (-1, 1), shape=(size, size), format="csr")

    plus, minus = generator(1), generator(-1)

    def run(m):
        flip = -1j * m * eye(size, format="csr")
        matrix = bmat([[plus, flip], [flip, minus]], format="csr")
        out = expm_multiply(float(DURATION) * matrix, initial, traceA=0)
        if abs(np.linalg.norm(out) - 1) > 1e-8:
            raise ArithmeticError(
                "The exponential action lost the requested norm accuracy."
            )
        return out

    lower, upper = run(mass), run(mass + GAP)
    pl, pu = probability(lower, inside), probability(upper, inside)
    coherence = np.vdot(
        lower.reshape(2, -1)[:, inside], upper.reshape(2, -1)[:, inside]
    )
    r, _, proper = ray()
    return {
        "cells_per_Rs": divisions,
        "rest_coupling": mass,
        "rest_gap": GAP,
        "initial_mass_outside": probability(initial, radius > 1),
        "both_labels_inside_min": min(pl, pu),
        "mean_radius": float(
            np.sum(radius * np.sum(np.abs(lower.reshape(2, -1)) ** 2, axis=0))
        ),
        "ray_radius": float((r.low + r.high) / 2),
        "conditional_visibility": 2 * abs(coherence) / (pl + pu),
        "conditional_clock_time": -np.angle(coherence) / GAP,
        "ray_proper_time": float((proper.low + proper.high) / 2),
    }


def reproduce(path):
    with path.open("w", newline="") as fp:
        table = None
        for mass in (600, 1200, 2400):
            for n in (400, 800, 1600):
                result = propagate(n, mass)
                if table is None:
                    table = csv.DictWriter(fp, fieldnames=result)
                    table.writeheader()
                table.writerow(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    reproduce(parser.parse_args().out)
