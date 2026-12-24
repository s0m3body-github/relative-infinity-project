"""Read band peaks from the two measured panels of Lechevalier et al., Figure 3."""

import argparse
import csv
from pathlib import Path

import numpy as np
from PIL import Image


def zone(profile):
    n = len(profile)
    borders = []
    for lo, hi in ((0.20, 0.31), (0.69, 0.80)):
        start, stop = round(n * lo), round(n * hi)
        strip = profile[start:stop]
        borders.append(start + np.flatnonzero(strip > 0.8 * strip.max()).mean())
    return np.mean(borders), (borders[1] - borders[0]) / 2


def read_peak(spectrum, axis):
    spectrum[abs(axis) > 0.94] = 0
    peak = int(spectrum.argmax())

    def width(fraction):
        low = high = peak
        cut = fraction * spectrum[peak]
        while low and spectrum[low - 1] >= cut:
            low -= 1
        while high + 1 < len(spectrum) and spectrum[high + 1] >= cut:
            high += 1
        return axis[low], axis[high]

    a, b = width(0.9)
    hi, lo = width(0.5)
    return (a + b) / 2, (hi - lo) / 2


def extract(source):
    art = np.array(Image.open(source).convert("RGB")).astype(int)
    if art.shape[:2] != (1543, 1750):
        raise ValueError("Expected the original journal Figure 3 artwork")
    results = []
    # The paper identifies the dashed white box as the first Brillouin zone.
    # The full printed axes also cover two zones. Only the upper panels are measurements.
    for phase, x0, x1, y0, y1 in (
        (0.5, 95, 734, 141, 713),
        (0.8, 1000, 1653, 145, 709),
    ):
        data = art[y0:y1, x0:x1, :]
        height, width, _ = data.shape
        white = np.min(data, axis=2) > 220
        cx, dx = zone(white.sum(axis=0))
        cy, dy = zone(white.sum(axis=1))
        green = np.where(np.ptp(data, axis=2) > 30, data[:, :, 1], 0)
        for q in np.arange(-7, 8, 2) / 8:
            centers = []
            for xmid, xscale, ymid, yscale in (
                (cx, dx, cy, dy),
                ((width - 1) / 2, (width - 1) / 4, (height - 1) / 2, (height - 1) / 4),
            ):
                x = round(xmid + xscale * q)
                spectrum = np.median(green[:, x - 1 : x + 2], axis=1)
                centers.append(read_peak(spectrum, (ymid - np.arange(height)) / yscale))
            (peak, halfwidth), (frame_peak, _) = centers
            results.append(
                [
                    phase,
                    q,
                    round(float(peak), 6),
                    round(float(halfwidth), 6),
                    round(float(frame_peak), 6),
                ]
            )
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = extract(args.source)
    with args.output.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            (
                "phase_pi",
                "momentum_pi",
                "peak_pi",
                "half_display_width_pi",
                "frame_peak_pi",
            )
        )
        w.writerows(rows)
