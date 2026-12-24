"""Audit the weak-pulse premise and forecast the chip's 120 mW longitudinal image."""

import argparse
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import ceil, floor, pi, sin
from pathlib import Path
from statistics import mean, median

from gravity.static_fields.compare_static_gravity import root_bounds
from simulator.local import rotation
from ..angular import weight
from ..coupling import MU_B_OVER_H
from .closure import HERE, rate_per_gauss

TIMES_US = {"plus_x": 40, "minus_x": 20, "pi_z": 20, "pi_y": 150}
GRAY_SUM = 25 * 255
DISPLAY = Q(1, 50)
BIN_G = Q(3, 640)
BITS = 35


def readings():
    with (HERE / "population_readings.csv").open() as f:
        return [{k: int(v) for k, v in row.items()} for row in csv.DictReader(f)]


def strong_fraction_lower(p):
    """If the mean probability is p, bound the weight with half-angle > 1/4."""
    return max(Q(0), (16 * p - 1) / 15)


def doubled_population(first, second):
    """Two moments of the local excitation probabilities fix the doubled-area mean."""
    if not (0 <= first <= 1 and first**2 <= second <= first):
        raise ValueError("Inconsistent first and second moments for probabilities")
    return 4 * (first - second)


def diagnostic(row):
    rates = {k: Q(row[k], GRAY_SUM * t * t) for k, t in TIMES_US.items()}
    left = 6 * rates["plus_x"] + rates["minus_x"]
    right = 2 * (rates["pi_z"] + rates["pi_y"])
    return (right - left) / (right + left)


@lru_cache(None)
def turns_per_bin():
    # u/(2π) = f*t/2. Convert from tesla and seconds for 20 µs at 120 mW.
    moment = root_bounds(Q(3, 2) * weight(1, -1, 0), 10**14)
    factor = BIN_G * MU_B_OVER_H * Q(1, 10000) * Q(TIMES_US["pi_z"], 2000000)
    return tuple(factor * m for m in moment)


def resonant_interval(lo, hi):
    """Enclose sin²(2π turns) including each interior extremum."""
    if lo > hi:
        raise ValueError("Unordered angle interval")
    ends = [rotation(t, BITS)[1] ** 2 for t in (lo, hi)]
    # |d sin²(u)/du| <= 1. rotation guarantees an angular error <= 2^-BITS.
    err = Q(1, 2**BITS)
    low = max(0, min(ends) - err)
    high = min(1, max(ends) + err)
    if ceil(2 * lo) <= floor(2 * hi):
        low = Q(0)
    if ceil(2 * lo - Q(1, 2)) <= floor(2 * hi - Q(1, 2)):
        high = Q(1)
    return low, high


@lru_cache(None)
def bin_interval(first, last):
    if not 0 < first <= last < 63:
        return None
    lo, hi = turns_per_bin()
    return resonant_interval(lo * first, hi * (last + 1))


@lru_cache(None)
def prediction(b, reference=False):
    if not 0 < b < 63:
        return None
    center = Q(2 * b + 1, 2)
    if reference:
        cycles = (
            float(center * BIN_G)
            * rate_per_gauss("pi_z", True)
            * TIMES_US["pi_z"]
            / 1000
        )
        return sin(pi * cycles) ** 2
    return float(rotation(center * sum(turns_per_bin()) / 2, BITS)[1] ** 2)


def forecast(row):
    b = row["movie_bin"]
    pred, ref = prediction(b), prediction(b, True)
    obs = Q(row["pi_z"], GRAY_SUM)
    result = dict(observed=float(obs), hajduch=pred, standard=ref)
    if pred is None:
        return result
    lo, hi = bin_interval(b, b)
    flexible = bin_interval(row["movie_min"], row["movie_max"])
    result.update(
        hajduch_minus_observed=pred - float(obs),
        standard_minus_observed=ref - float(obs),
        hajduch_minus_standard=pred - ref,
        p_lower=float(lo),
        p_upper=float(hi),
        compatible=lo <= obs + DISPLAY and hi >= obs - DISPLAY,
    )
    if flexible:
        observed_min = Q(row["pi_z_min"], GRAY_SUM) - DISPLAY
        observed_max = Q(row["pi_z_max"], GRAY_SUM) + DISPLAY
        result["registration_compatible"] = (
            flexible[0] <= observed_max and flexible[1] >= observed_min
        )
    return result


def translations(rows):
    """Use the same translation at every site; hold the comparison set fixed."""
    common = [r for r in rows if 0 < r["movie_min"] and r["movie_max"] < 63]
    offsets = [(dz, dx) for dz in (-1, 0, 1) for dx in (-1, 0, 1)]
    for dz, dx in offsets:
        for j, i in offsets:
            errors, matches = [], 0
            for row in common:
                b = row[f"field_{dz}_{dx}"]
                obs = Q(row[f"target_{j}_{i}"], GRAY_SUM)
                lo, hi = bin_interval(b, b)
                matches += lo <= obs + DISPLAY and hi >= obs - DISPLAY
                errors.append(prediction(b) - float(obs))
            yield dict(
                field_drow=dz,
                field_dcol=dx,
                image_drow=j,
                image_dcol=i,
                sites=len(common),
                overlaps=matches,
                rms=mean(e * e for e in errors) ** 0.5,
            )


def report(out):
    rows = readings()
    joint = [r for r in rows if r["row"] > 64]  # Top row touches the CPW inset.
    out.mkdir(parents=True, exist_ok=True)
    weak = []
    for r in joint:
        record = dict(row=r["row"], col=r["col"], imbalance=float(diagnostic(r)))
        for k in TIMES_US:
            p = Q(r[k], GRAY_SUM)
            conservative = Q(r[k + "_min"], GRAY_SUM) - DISPLAY
            record[k] = float(p)
            record[k + "_min_strong_weight"] = float(
                strong_fraction_lower(conservative)
            )
        weak.append(record)
    full = [
        dict(row=r["row"], col=r["col"], movie_bin=r["movie_bin"], **forecast(r))
        for r in rows
    ]
    shifts = list(translations(rows))
    print("Same sites at every translation", shifts[len(shifts) // 2])
    print(
        "Common-translation overlaps and RMS, min/max",
        [
            (min(r[k] for r in shifts), max(r[k] for r in shifts))
            for k in ("overlaps", "rms")
        ],
    )
    for name, table in (
        ("weak_screen", weak),
        ("forecast", full),
        ("translations", shifts),
    ):
        with (out / (name + ".csv")).open("w", newline="") as f:
            w = csv.DictWriter(f, list(dict.fromkeys(k for r in table for k in r)))
            w.writeheader()
            w.writerows(table)
    for k in TIMES_US:
        print(
            k,
            "robust sites, median and largest lower bound",
            sum(r[k + "_min_strong_weight"] > 0 for r in weak),
            median(r[k + "_min_strong_weight"] for r in weak),
            max(r[k + "_min_strong_weight"] for r in weak),
        )
    print(
        "Joint locations with at least one positive lower bound",
        sum(any(r[k + "_min_strong_weight"] > 0 for k in TIMES_US) for r in weak),
    )
    print(
        "Diagnostic D (min, median, max)",
        min(r["imbalance"] for r in weak),
        median(r["imbalance"] for r in weak),
        max(r["imbalance"] for r in weak),
    )
    valid = [r for r in full if r["hajduch"] is not None]
    print(
        "Usable / total; overlapping at nominal registration",
        len(valid),
        len(full),
        sum(r["compatible"] for r in valid),
    )
    print(
        "Registration envelope (compatible, evaluable)",
        sum(bool(r.get("registration_compatible")) for r in valid),
        sum("registration_compatible" in r for r in valid),
    )
    print(
        "Signed mean, population RMSE, constant half-population RMSE",
        mean(r["hajduch_minus_observed"] for r in valid),
        mean(r["hajduch_minus_observed"] ** 2 for r in valid) ** 0.5,
        mean((0.5 - r["observed"]) ** 2 for r in valid) ** 0.5,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("build/chip-population"))
    report(p.parse_args().out)
