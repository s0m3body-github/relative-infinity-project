"""Measure the echo axis on disjoint time windows of the four deposited I/Q traces."""

import argparse
import csv
import hashlib
from fractions import Fraction as F
from io import TextIOWrapper
from math import atan2, degrees
from pathlib import Path
from statistics import mean
from zipfile import ZipFile

from ..phase_scan.scans import write
from .calibration import det, dot, line_radius_sq, sub
from gravity.static_fields.compare_static_gravity import root_bounds


ARCHIVE = Path(__file__).parents[1] / "broadening" / "Figure2_panelc.zip"


def vector_mean(points):
    return tuple(map(mean, zip(*points, strict=True)))


def angle(u, v):
    # Signed angle of two axes, modulo a physically allowed sign reversal.
    return (degrees(atan2(float(det(u, v)), float(dot(u, v)))) + 90) % 180 - 90


def study():
    if (
        hashlib.md5(ARCHIVE.read_bytes()).hexdigest()
        != "d9dc36f8168fcf3471831083ebcee9ae"
    ):
        raise ValueError("File differs from the Zenodo release")
    rows = []
    with ZipFile(ARCHIVE) as archive:
        for label in ("0011", "0110_Re", "0110_Im", "1122"):
            channels = []
            for part in ("real", "imag"):
                name = f"superposition (0)-i(1) echoes/{label} - {part}_data.txt"
                with archive.open(name) as stream:
                    data = csv.reader(TextIOWrapper(stream))
                    next(data)
                    channel = []
                    for j, (time, value) in enumerate(data):
                        if F(time) != F(j, 25_000_000):
                            raise ValueError("Unexpected time grid")
                        channel.append(F(value))
                    channels.append(channel)
            p = list(zip(*channels, strict=True))
            base = vector_mean(p[150:300])
            left, right = vector_mean(p[32:63]), vector_mean(p[63:94])
            a, b = sub(left, base), sub(right, base)
            # Equal 15-sample training halves centred on indices 39 and 55.
            early, late = (sub(vector_mean(p[j : j + 15]), base) for j in (32, 48))
            measured = angle(a, b)
            slope = angle(early, late) / 16
            # Extrapolate from the late training centre to the target centre 78.
            forecast = (angle(a, late) + (78 - 55) * slope + 90) % 180 - 90
            tail = [
                sub(vector_mean(p[j : j + 31]), base) for j in range(300, len(p) - 30)
            ]
            min_r_sq = line_radius_sq(base, left, right)
            max_tail_sq = max(dot(v, v) for v in tail)
            root = lambda s: float(root_bounds(s, 10**12)[1])
            rows.append(
                dict(
                    channel=label,
                    samples=len(p),
                    tail_windows=len(tail),
                    rising_magnitude=root(dot(a, a)),
                    falling_magnitude=root(dot(b, b)),
                    angle_observed_deg=measured,
                    fixed_prediction_deg=0,
                    slope_prediction_deg=forecast,
                    fixed_minus_observed_deg=-measured,
                    slope_minus_observed_deg=(forecast - measured + 90) % 180 - 90,
                    minimum_line_radius=root(min_r_sq),
                    tail_max=root(max_tail_sq),
                    tail_rms=root(mean(dot(v, v) for v in tail)),
                    minimum_exceeds_tail_max=min_r_sq > max_tail_sq,
                )
            )
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    write(p.parse_args().out, study())
