"""Check the deposited finite-element field against a solid-angle integral of the source."""

import argparse
import csv
import json
from functools import lru_cache
from itertools import product
from math import hypot, pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss

G = 6.67430e-11
DENSITY = 19300.0
INNER = 0.005
OUTER = 0.0127
HALF_HEIGHT = 0.0127
SLOT = 0.0057


@lru_cache(maxsize=8)
def quadrature(order, slotted):
    p, w = leggauss(order)
    r = ((p + 1) * (OUTER - INNER) / 2 + INNER)[:, None]
    beta = np.arcsin(SLOT / (2 * r)) if slotted else 0.0
    angle = beta + (pi - beta) * (p + 1)
    weight = (OUTER - INNER) / 2 * r * w[:, None] * (pi - beta) * w
    return r, np.cos(angle), weight


def cylinder(x, z, orientation, order=64):
    r, c, weight = quadrature(order, orientation != 0)
    # Positive output denotes downward acceleration at positive z, as in the archive.
    dist = r * r + x * x - 2 * (orientation or 1) * x * r * c
    integrand = 1 / np.sqrt(dist + (z - HALF_HEIGHT) ** 2) - 1 / np.sqrt(
        dist + (z + HALF_HEIGHT) ** 2
    )
    return float(G * DENSITY * 1e9 * np.sum(weight * integrand))


def annulus_axis(z):
    def disk(height):
        return hypot(OUTER, height) - hypot(INNER, height)

    return 2 * pi * G * DENSITY * 1e9 * (disk(z - HALF_HEIGHT) - disk(z + HALF_HEIGHT))


def sample(archive):
    data = np.loadtxt(archive, delimiter=",", skiprows=1)
    x, z = data[:, 0], data[:, 1]
    selected = []
    for target_x, target_z in product(
        (-0.008, -0.004, 0, 0.004, 0.008),
        (-0.020, -0.016, -0.010, -0.006, 0.006, 0.010, 0.016, 0.020),
    ):
        i = int(np.argmin((x - target_x) ** 2 + (z - target_z) ** 2))
        selected.append((i + 1, *data[i]))
    if len({r[0] for r in selected}) != len(selected):
        raise ValueError("Sampling rule selects a duplicate field-map point")
    return selected


def study(data):
    report = {}
    for name, orientation in (
        ("annulus", 0),
        ("slot_positive_x", 1),
        ("slot_negative_x", -1),
    ):
        residuals = []
        change = []
        for _, x, z, observed in data:
            predicted = cylinder(x, z, orientation, 128)
            residuals.append(predicted - observed)
            change.append(abs(predicted - cylinder(x, z, orientation, 64)))
        report[name] = {
            "rms_nm_s2": sqrt(np.mean(np.square(residuals))),
            "max_quadrature_change": max(change),
            "max_abs_nm_s2": max(map(abs, residuals)),
        }
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    data = sample(args.archive)
    with (args.out / "field_sample.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(("archive_row", "x_m", "z_m", "downward_nm_s2"))
        writer.writerows(data)
    (args.out / "field_comparison.json").write_text(
        json.dumps(study(data), indent=2) + "\n"
    )
