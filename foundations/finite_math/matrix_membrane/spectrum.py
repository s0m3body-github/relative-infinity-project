"""Open-line photonic crystal resonance test, Ozbay et al. Fig. 2 and Table I."""

import csv
from fractions import Fraction as F
from itertools import product
from math import sqrt
from pathlib import Path

from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational
from .loop import open_chain_generator

SOURCE = "https://cubukcu.ucsd.edu/Cubukcu_Lab-UCSD/Publications_files/jqe02.pdf"
ROUNDING = F(1, 2000)


def data():
    with Path(__file__).with_name("resonances.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    calibration = tuple(F(row["measured"]) for row in rows if row["cavities"] == "2")
    return calibration, [row for row in rows if row["cavities"] == "3"]


def frequency_bounds(pair, site_weight):
    low, high = map(rational, pair)
    if high <= low:
        raise ValueError("The two measured pair resonances must be in ascending order.")
    center, j = (high + low) / 2, (high - low) / 2
    exchange = open_chain_generator(connected=True)
    full = open_chain_generator()
    eta = rational(site_weight)
    # The antisymmetric end mode decouples. Diagonalize the remaining bright pair.
    delta = j * eta * (full[1][1] - full[0][0])
    bright_center = center + delta / 2
    lo, hi = root_bounds((delta / 2) ** 2 + 2 * (j * exchange[0][1]) ** 2, 10**14)
    return (
        (bright_center - hi, bright_center - lo),
        (center, center),
        (bright_center + lo, bright_center + hi),
    )


def standard_modes(pair):
    low, high = map(float, pair)
    center, j = (low + high) / 2, (high - low) / 2
    return center - sqrt(2) * j, center, center + sqrt(2) * j


def pair_corners(pair):
    return product(*[(v - ROUNDING, v + ROUNDING) for v in pair])


def degree_weight_bounds(pair, peaks):
    # The two adjacent spacings differ by eta times the pair half-splitting.
    a, b, c = peaks
    defect = c - 2 * b + a
    possible = [
        (defect + s * 4 * ROUNDING) / ((h - l) / 2)
        for l, h in pair_corners(pair)
        for s in (-1, 1)
    ]
    return min(possible), max(possible)


def affine_floor(peaks):
    """Lower bound on the largest peak error for either orientation of the bare spectrum."""
    a, b, c = peaks
    invariant = min(abs(c - 3 * b + 2 * a), abs(2 * c - 3 * b + a))
    return max(F(0), invariant / 6 - ROUNDING)


if __name__ == "__main__":
    from simulator.evidence import open_cavity_spectrum

    pair, records = data()
    peaks = [F(row["measured"]) for row in records]
    for label, weight in (
        ("Independently specified site energies", 0),
        ("Equal link square", 1),
    ):
        result = open_cavity_spectrum(weight)
        print(label, result["status"])
        for point in result["comparison"]["points"]:
            print(
                point["setting"],
                "observed",
                point["observed"],
                "predicted",
                f'{point["hajduch"]:.7f}',
                "signed error",
                f'{point["hajduch_minus_observed"]:+.7f}',
                "standard signed error",
                f'{point["standard_minus_observed"]:+.7f}',
            )
    print(
        "Center shift / pair hopping, using reported digits:",
        *degree_weight_bounds(pair, peaks),
    )
    print(
        "Minimum mismatch for either 2:1 spacing, using reported digits:",
        affine_floor(peaks),
    )
