"""Reconstruct the T18 free-decay lengths and forecast counts from each first position."""

import csv
from itertools import groupby
from math import exp, log, sqrt
from pathlib import Path
from statistics import linear_regression

from . import hydrogen

# High-frequency quantum-beat velocity, Kelley Table 17 (cm/s); independent of the free-decay slope.
VELOCITY = 4.230e8


def traces():
    ordinary = next(hydrogen.width_records())
    gamma = 1 / sqrt(1 - (VELOCITY / (100 * hydrogen.atom.C)) ** 2)
    with (Path(__file__).parent / "data/kelley_t18.csv").open(newline="") as fp:
        for setting, rows in groupby(csv.DictReader(fp), key=lambda r: r["set"]):
            records = list(rows)
            distance = [2.54 * float(r["z_inches"]) for r in records]
            signal = [int(r["total"]) - int(r["background"]) for r in records]
            slope = -linear_regression(distance, list(map(log, signal))).slope
            for x, v in zip(distance, signal, strict=True):
                dt = (x - distance[0]) / VELOCITY / gamma * 1e9
                ordinary_pred = signal[0] * exp(-dt / float(ordinary["ordinary_ns"]))
                doubled = signal[0] * exp(-dt / float(ordinary["doubled_ns"]))
                length = signal[0] * exp(-dt / float(ordinary["length_ns"]))
                yield {
                    "set": setting,
                    "distance_cm": x,
                    "calibration_point": x == distance[0],
                    "net_counts": v,
                    "ordinary_counts": ordinary_pred,
                    "doubled_counts": doubled,
                    "standard_counts": length,
                    "doubled_minus_observed": doubled - v,
                    "standard_minus_observed": length - v,
                    "doubled_minus_standard": doubled - length,
                    "fit_inverse_cm": slope,
                    "inferred_proper_ns": 1e9 / (VELOCITY * gamma * slope),
                }
