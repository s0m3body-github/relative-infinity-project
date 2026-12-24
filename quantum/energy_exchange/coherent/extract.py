"""Extract the population traces and measured spectral peaks from the two primary papers."""

import argparse
import csv
import re
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET

import numpy as np
from PIL import Image
from scipy.ndimage import binary_opening, median_filter
from scipy.signal import find_peaks

from quantum.energy_exchange.cavity_peaks import SEGMENT

HERE = Path(__file__).resolve().parent
LINE = re.compile(r"[ML] ([\d.]+) ([\d.]+)")


def save(path, header, rows):
    with path.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        writer.writerows(rows)


def circuit(pdf, tmp, out):
    svg = tmp / "circuit.svg"
    subprocess.run(["pdftocairo", "-svg", "-f", "3", "-l", "3", pdf, svg], check=True)
    marks, axes, frames, peaks, widths, freq_ticks = [], [], set(), [], {}, []
    for p in ET.parse(svg).findall(".//{*}path"):
        if not p.get("stroke"):
            continue
        d = p.get("d", "")
        coords = np.array(LINE.findall(d), dtype=float)
        if len(coords) < 2:
            continue
        x, y = coords[0]
        if (
            len(coords) == 7
            and " Z M " in d
            and 59 < x < 313
            and 184 < y < 365
            and np.ptp(coords[:, 0]) < 3
            and p.get("stroke", "").startswith("rgb(19.999")
        ):
            marks.append((x, (min(coords[:, 1]) + max(coords[:, 1])) / 2))
        if 60 < x < 61 and len(coords) == 5 and coords[1, 0] > 312 and 184 < y < 335:
            frames.add(y)
        seg = np.array(SEGMENT.findall(d), dtype=float)
        if len(seg) == 12 and 310 < x < 311 and 207 < y < 359:
            axes.append(y)
        if 370 < y < 480:
            if (
                len(seg) == 2
                and all(seg[:, 0] == seg[:, 2])
                and np.allclose(seg[:, 1], y)
                and 385 < x < 500
            ):
                widths[round(y, 2)] = sorted(seg[:, 0])
            elif (
                len(seg) == 1
                and len(coords) == 4
                and 390 < x < 490
                and coords[2, 1] == coords[3, 1]
                and 3.9 < seg[0, 3] - y < 4.0
            ):
                peaks.append((y, x))
        if len(seg) == 21 and 347 < x < 348 and 345 < y < 346:
            freq_ticks = sorted(seg[(seg[:, 0] == seg[:, 2]) & (seg[:, 1] < 190), 0])
    assert len(freq_ticks) == 7
    population_table(marks, frames, axes, 300, out / "circuit_population.csv")

    def mhz(x):
        return 20 + 120 * (x - freq_ticks[0]) / (freq_ticks[-1] - freq_ticks[0])

    assert max(abs(mhz(np.array(freq_ticks)) - np.arange(20, 141, 20))) < 0.01
    assert len(peaks) == len(widths) == 11
    rows = []
    for n, (y, x) in enumerate(sorted(peaks), 1):
        lo, hi = widths[round(y, 2)]
        assert lo < x < hi
        rows.append((n, *(f"{mhz(v):.3f}" for v in (lo, x, hi))))
    save(
        out / "circuit_spectrum.csv",
        ["n", "half_power_low_MHz", "peak_MHz", "half_power_high_MHz"],
        rows,
    )


def population_table(marks, frames, axes, samples, path):
    assert len(marks) == 6 * samples and len(frames) == len(axes) == 6
    traces = np.array(marks).reshape(6, samples, 2)
    rows = []
    for j, (pts, zero, half) in enumerate(
        zip(
            sorted(traces, key=lambda a: a[0, 1]),
            sorted(frames),
            sorted(axes),
            strict=True,
        ),
        1,
    ):
        time = (pts[:, 0] - pts[0, 0]) * (samples - 1) / (pts[-1, 0] - pts[0, 0])
        assert max(abs(time - np.arange(samples))) < 0.01 and 21 < half - zero < 24
        rows.extend(
            (j, i, f"{(v - zero) * 0.5 / (half - zero):.6f}")
            for i, v in enumerate(pts[:, 1])
        )
    save(path, ["trace_low_to_high", "nominal_ns", "readout_probability"], rows)


def fock(pdf, tmp, out):
    svg = tmp / "fock.svg"
    subprocess.run(["pdftocairo", "-svg", "-f", "2", "-l", "2", pdf, svg], check=True)
    marks, frames, axes = [], set(), []
    for p in ET.parse(svg).findall(".//{*}path"):
        if not p.get("stroke"):
            continue
        d = p.get("d", "")
        co = np.array(LINE.findall(d), dtype=float)
        if len(co) < 2:
            continue
        x, y = co[0]
        if (
            len(co) == 7
            and " Z M " in d
            and 69 < x < 324
            and 170 < y < 370
            and np.ptp(co[:, 0]) < 3
            and p.get("stroke", "").startswith("rgb(19.999")
        ):
            marks.append((x, (min(co[:, 1]) + max(co[:, 1])) / 2))
        if 69 < x < 71 and len(co) == 5 and co[1, 0] > 322 and 160 < y < 340:
            frames.add(y)
        if 319 < x < 320 and 180 < y < 370 and len(SEGMENT.findall(d)) == 10:
            axes.append(y)
    population_table(marks, frames, axes, 100, out / "fock_population.csv")


def atom(pdf, tmp, out):
    subprocess.run(
        ["pdfimages", "-f", "3", "-l", "3", "-png", pdf, tmp / "atom"], check=True
    )
    ink = np.asarray(Image.open(tmp / "atom-000.png").convert("L")) < 128
    assert ink.shape == (2177, 2219)
    ticks = np.flatnonzero(ink[1986, 990:1653]) + 990
    centers = np.array(
        [s.mean() for s in np.split(ticks, np.flatnonzero(np.diff(ticks) > 1) + 1)]
    )
    assert len(centers) == 4
    pixel = np.arange(1024, 1620)
    freq = (pixel - centers[0]) * 150 / (centers[-1] - centers[0])
    assert (
        max(
            abs(
                150 * (centers - centers[0]) / (centers[-1] - centers[0])
                - np.arange(4) * 50
            )
        )
        < 0.4
    )
    rows = []
    for panel, (top, bottom) in zip(
        "abcd", [(13, 503), (503, 993), (993, 1483), (1483, 1973)], strict=True
    ):
        # Short dotted vertical theory guides disappear under a horizontal opening.
        cropped = ink[top + 32 : bottom - 7, pixel[0] : pixel[-1] + 1]
        clean = binary_opening(cropped, structure=np.ones((1, 6), bool))
        y = np.array(
            [
                np.median(np.flatnonzero(col)) if np.any(col) else np.nan
                for col in clean.T
            ]
        )
        valid = np.isfinite(y)
        amp = -median_filter(np.interp(pixel, pixel[valid], y[valid]), size=5)
        in_band = (freq > 30) & (freq < 110)
        heights = amp[in_band].max() - amp[in_band].min()
        indexes, _ = find_peaks(amp[in_band], prominence=0.08 * heights, distance=20)
        rows.extend((panel, f"{v:.2f}") for v in freq[in_band][indexes])
    save(out / "atomic_spectrum.csv", ["panel", "peak_kHz"], rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("circuit_pdf", type=Path)
    parser.add_argument("atomic_pdf", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    a = parser.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as tmp:
        circuit(a.circuit_pdf, Path(tmp), a.out)
        fock(a.circuit_pdf, Path(tmp), a.out)
        atom(a.atomic_pdf, Path(tmp), a.out)
