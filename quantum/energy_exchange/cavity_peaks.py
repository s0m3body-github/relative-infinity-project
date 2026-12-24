"""Recover the six peak markers in Hofheinz et al. Fig. 2d and predict their locations."""

import argparse
import csv
import re
import subprocess
import xml.etree.ElementTree as ET
from collections import defaultdict
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from tempfile import TemporaryDirectory

# The SVG paths retain the common PDF coordinate system before an affine transform.
SEGMENT = re.compile(r"M ([\d.]+) ([\d.]+) L ([\d.]+) ([\d.]+) Z")


def extract(pdf):
    with TemporaryDirectory() as tmp:
        svg = Path(tmp) / "page.svg"
        subprocess.run(
            ["pdftocairo", "-f", "2", "-l", "2", "-svg", pdf, svg], check=True
        )
        root = ET.parse(svg)
    peaks = []
    axes = []
    for path in root.iter("{http://www.w3.org/2000/svg}path"):
        segments = [tuple(map(F, s)) for s in SEGMENT.findall(path.get("d", ""))]
        if len(segments) == 18 and all(
            x == u and 3 < v - y < 5 and x > 375 for x, y, u, v in segments
        ):
            peaks.append(segments)
        if len(segments) == 22:
            # Five interior horizontal-axis ticks at 20,40,60,80,100 MHz.
            ticks = sorted(
                x
                for x, y, u, v in segments
                if x == u and 173 < y < 175 and 2 < v - y < 3
            )
            if len(ticks) == 5:
                axes.append(ticks)
    assert len(peaks) == len(axes) == 1
    ticks = axes[0]

    def frequency(x):
        return 20 + 80 * (x - ticks[0]) / (ticks[-1] - ticks[0])

    for j, tick in enumerate(ticks, start=1):
        assert abs(frequency(tick) - 20 * j) < F("0.005")
    rows = defaultdict(list)
    for x, y, _, _ in peaks[0]:
        rows[y].append(frequency(x))
    assert len(rows) == 6 and all(len(v) == 3 for v in rows.values())
    # The three marks at each photon number are the two -3 dB endpoints and the maximum.
    return [sorted(rows[y]) for y in sorted(rows)]


def root_interval(square, scale=1000):
    k = isqrt(int(square * scale**2))
    lo, hi = F(k, scale), F(k + 1, scale)
    assert lo**2 <= square < hi**2
    return lo, hi


def write_records(pdf, output):
    peaks = extract(pdf)
    first = peaks[0][1]
    splitting = F(36)  # Fig. 1b spectroscopic splitting, MHz
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "n",
                "minus3dB_low_MHz",
                "peak_MHz",
                "minus3dB_high_MHz",
                "prediction_low_MHz",
                "prediction_high_MHz",
                "role",
            ]
        )
        for n, (low, peak, high) in enumerate(peaks, start=1):
            lo, hi = root_interval(first**2 + (n - 1) * splitting**2)
            w.writerow(
                [
                    n,
                    *(f"{float(v):.3f}" for v in (low, peak, high, lo, hi)),
                    "calibrate detuning" if n == 1 else "comparison",
                ]
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pdf", type=Path)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    write_records(args.pdf, args.out)
