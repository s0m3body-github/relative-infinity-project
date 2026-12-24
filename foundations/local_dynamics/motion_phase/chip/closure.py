"""Four measured Rabi channels under a change of basis at one chip position."""

import argparse
import csv
from fractions import Fraction as Q
from math import sqrt
from pathlib import Path
from statistics import median

from ..angular import weight
from ..coupling import MU_B_OVER_H

HERE = Path(__file__).resolve().parent
FIELDS = ("plus_x", "minus_x", "pi_z", "pi_y")
# 2 B+² + 2 B−² − Bz² − By² = 0; fields follow the thesis's half-sum convention.
COEFF = dict(zip(FIELDS, (2, 2, -1, -1), strict=True))
BIN_G = Q(1, 640)
SOURCE = "https://edoc.ub.uni-muenchen.de/12095/1/Boehi_Pascal_A.pdf#page=116"


def readings():
    with (HERE / "map_bins.csv").open() as f:
        return [{k: int(v) for k, v in r.items()} for r in csv.DictReader(f)]


def grid(rows, row_offset=0, col_offset=0):
    return [
        r
        for r in rows
        if (r["col"] - 34) % 4 == col_offset and (r["row"] - 64) % 4 == row_offset
    ]


def complete(row):
    return all(0 < row[k] < 63 for k in FIELDS)


def rate_per_gauss(field, reference=False):
    q = {"plus_x": 1, "minus_x": -1, "pi_z": 0, "pi_y": 0}[field]
    # Rabi cycles per second per G in kHz. Circular field amplitudes in this
    # source are 1/sqrt(2) of the normalized spherical components.
    if reference:
        moment = {1: sqrt(0.5), -1: sqrt(3), 0: sqrt(0.75)}[q]
    else:
        moment = sqrt(Q(3, 2) * weight(1, -1, q) * (2 if q else 1))
    return moment * float(MU_B_OVER_H) * 1e-7


def square_forecast(inputs, target):
    """Enclose B_target² given exactly three interior display bins. Units are bins²."""
    if set(inputs) != set(FIELDS) - {target}:
        raise ValueError("Provide the three other channels only.")
    lo = mid = hi = Q(0)
    for k, b in inputs.items():
        if not 0 < b < 63:
            raise ValueError(
                "End colors can denote censored, thresholded or saturated measurements."
            )
        scale = -Q(COEFF[k], COEFF[target])
        ends = (scale * b * b, scale * (b + 1) ** 2)
        lo += min(ends)
        hi += max(ends)
        mid += scale * (b + Q(1, 2)) ** 2
    return lo, mid, hi


def compare(row, target, reference=False):
    inputs = {k: row[k] for k in FIELDS if k != target}
    if any(v in (0, 63) for v in inputs.values()):
        return None
    lo, mid, hi = square_forecast(inputs, target)
    # Repeat in rate variables using Ω−² + 6Ω+² = 2Ωπ,z² + 2Ωπ,y².
    if reference:
        rate_coeff = {"plus_x": 6, "minus_x": 1, "pi_z": -2, "pi_y": -2}
        central_square = (
            -sum(
                rate_coeff[k]
                * ((b + 0.5) * float(BIN_G) * rate_per_gauss(k, True)) ** 2
                for k, b in inputs.items()
            )
            / rate_coeff[target]
        )
    else:
        central_square = float(mid) * float(BIN_G) ** 2 * rate_per_gauss(target) ** 2
    b = row[target]
    return {
        "prediction_khz": sqrt(central_square) if central_square >= 0 else None,
        "observed_khz": (
            None if b in (0, 63) else (b + 0.5) * float(BIN_G) * rate_per_gauss(target)
        ),
        "negative_center": mid < 0,
        "negative_entire_bin": hi < 0,
        "bins_compatible": (
            None if b in (0, 63) else (lo <= (b + 1) ** 2 and hi >= b * b)
        ),
    }


def sum_check(row):
    if not complete(row):
        return None

    def difference(first, second):
        return (second - first) / (second + first)

    left, right = FIELDS[:2], FIELDS[2:]

    def pair(keys, offset):
        return sum((row[k] + offset) ** 2 for k in keys)

    # Eq. 4.2.3: L = B+²+B−², R = (Bz²+By²)/2.
    l = (pair(left, 0), pair(left, Q(1, 2)), pair(left, 1))
    r = tuple(pair(right, delta) / 2 for delta in (0, Q(1, 2), 1))
    lo, mid, hi = difference(l[2], r[0]), difference(l[1], r[1]), difference(l[0], r[2])
    b = row["normalized_difference"]
    # Endpoint bins in the published residual panel can clip out-of-range data.
    dlo, dhi = Q(b, 80) - Q(2, 5), Q(b + 1, 80) - Q(2, 5)
    agrees = (b == 0 or hi >= dlo) and (b == 63 or lo <= dhi)
    return float(mid), agrees


def summarize(rows, target):
    results = [compare(r, target) for r in rows]
    candidates = [v for v in results if v is not None]
    valid = [v for v in candidates if v["observed_khz"] is not None]
    residuals = [
        v["prediction_khz"] - v["observed_khz"]
        for v in valid
        if v["prediction_khz"] is not None
    ]
    return {
        "grid": len(rows),
        "usable_inputs": len(candidates),
        "target_readable": len(valid),
        "negative_centers": sum(v["negative_center"] for v in valid),
        "negative_intervals": sum(v["negative_entire_bin"] for v in valid),
        "overlapping_bins": sum(v["bins_compatible"] for v in valid),
        "point_predictions": len(residuals),
        "mean_residual_khz": sum(residuals) / len(residuals),
        "rms_khz": sqrt(sum(x * x for x in residuals) / len(residuals)),
    }


def report(out):
    rows = readings()
    positions = grid(rows)
    out.mkdir(parents=True, exist_ok=True)
    with (out / "map_forecasts.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            (
                "row",
                "col",
                "target",
                "prediction_khz",
                "observed_bin",
                "bin_center_khz",
                "standard_khz",
                "signed_residual_khz",
                "standard_residual_khz",
                "hajduch_minus_standard_khz",
                "status",
            )
        )
        for r in positions:
            for target in FIELDS:
                score = compare(r, target)
                ref = compare(r, target, True)
                pred = score and score["prediction_khz"]
                other = ref and ref["prediction_khz"]
                b = r[target]
                obs = (
                    None
                    if b in (0, 63)
                    else (b + 0.5) * float(BIN_G) * rate_per_gauss(target)
                )
                status = (
                    "input censored"
                    if score is None
                    else (
                        "target censored"
                        if obs is None
                        else (
                            "negative square"
                            if pred is None
                            else "overlap" if score["bins_compatible"] else "disjoint"
                        )
                    )
                )
                w.writerow(
                    (
                        r["row"],
                        r["col"],
                        target,
                        pred,
                        b,
                        obs,
                        other,
                        None if pred is None or obs is None else pred - obs,
                        None if other is None or obs is None else other - obs,
                        None if other is None or pred is None else pred - other,
                        status,
                    )
                )
    for k in FIELDS:
        print(k, summarize(positions, k))
    checks = [s for r in positions if (s := sum_check(r)) is not None]
    print(
        "Complete sites, within 25% of balance, matching printed residual bins, median |D|:",
        len(checks),
        sum(abs(d) <= 0.25 for d, ok in checks),
        sum(ok for d, ok in checks),
        median(abs(d) for d, ok in checks),
    )
    for k in ("plus_x", "pi_z"):
        values = [
            summarize(grid(rows, j, i), k)["rms_khz"]
            for i in range(4)
            for j in range(4)
        ]
        print(k, "grid origin RMS range:", min(values), max(values))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/rubidium-chip"))
    report(parser.parse_args().out)
