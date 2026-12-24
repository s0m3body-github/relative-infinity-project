"""Replay the reduced finite calculation and the frozen full spin-1 reference."""

import json
from math import sqrt
from pathlib import Path

from .finite import intervals

HERE = Path(__file__).resolve().parent


def chi_square(residual, se, calibration):
    """Whiten with the Cholesky factor of diag(se²) plus calibration covariance."""
    chol, whitened = [], []
    for i, factors in enumerate(calibration):
        row = []
        for j in range(i):
            cov = sum(x * y for x, y in zip(factors, calibration[j]))
            row.append((cov - sum(x * y for x, y in zip(row, chol[j]))) / chol[j][j])
        variance = se[i] ** 2 + sum(x * x for x in factors) - sum(x * x for x in row)
        diagonal = sqrt(variance)
        whitened.append(
            (residual[i] - sum(x * y for x, y in zip(row, whitened))) / diagonal
        )
        chol.append(row + [diagonal])
    return sum(x * x for x in whitened)


def records(sample):
    data = json.loads((HERE / "fixture.json").read_text())
    drive, field, _, hyperfine, decay = data["reduced_parameters"]
    bands = intervals(drive, field, hyperfine, decay)
    times = list(range(416, 801, 16))
    finite = [float(sum(bands[t // 8 - 1]) / 2) for t in times]
    x, se = [], []
    for bright, dark, signal in data["samples"][sample]:
        value = (bright - signal) / (bright - dark)
        x.append(value)
        se.append(
            sqrt(signal + (1 - value) ** 2 * bright + value**2 * dark) / (bright - dark)
        )
    forecasts = []
    for p, k in [(finite, "zero_detuning"), (data["benchmark"], "spin")]:
        chi = chi_square([v - y for v, y in zip(p, x)], se, data[k + "_factors"])
        forecasts.append((p, chi))
    return list(zip(times, x, se)), forecasts
