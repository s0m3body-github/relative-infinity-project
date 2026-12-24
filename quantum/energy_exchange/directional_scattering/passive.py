"""Kannan et al. device A. Predict a relaxation scan from separate coherent splittings."""

import argparse
import csv
import hashlib
import json
import math
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET
from fractions import Fraction
from pathlib import Path
from statistics import mean

from simulator.local import rotation

from .data import HERE

SOURCE = "https://doi.org/10.1038/s41586-020-2529-9"
PDF_SHA = "62302e666638f6731c6a974986b9d0e7404bc0a3cf48b232f41d963936c94e75"
F0 = 4.645
FLOOR = 1 / 31.5
NUMBER = r"[-+]?(?:\d*\.\d+|\d+)(?:[eE][-+]?\d+)?"


def _extract_figure(group, color, xlabels, ylabels):
    dots = []
    xticks = []
    yticks = []
    bars = {}
    for path in group.findall(".//{*}path"):
        d = path.get("d", "")
        if (
            path.get("fill", "").startswith(color)
            and path.get("stroke") is None
            and d.count("C") == 8
        ):
            coords = list(map(float, re.findall(NUMBER, d)))
            x, y = coords[::2], coords[1::2]
            dots.append(((min(x) + max(x)) / 2, (min(y) + max(y)) / 2))
        if not re.fullmatch(r"M \S+ \S+ L \S+ \S+\s*", d) or not path.get("transform"):
            continue
        x, y, x1, y1 = map(float, re.findall(NUMBER, d))
        a, b, c, e, tx, ty = map(float, re.findall(NUMBER, path.get("transform")))
        if b or c:
            continue
        length = abs(x1 - x) + abs(y1 - y)
        if path.get("stroke") == "rgb(0%, 0%, 0%)" and 3.8 < length < 4.3:
            # Only the lower plot of the left figure, or the upper plot of the right.
            if color.startswith("rgb(12.") and ty < 125:
                continue
            if color.startswith("rgb(83.") and ty > 128:
                continue
            if abs(x1 - x) < 0.01 and y1 > y:
                xticks.append(tx + a * x)
            if abs(y1 - y) < 0.01 and x1 > x:
                yticks.append(ty + e * y)
        if (
            path.get("stroke", "").startswith(color)
            and 0 < abs(y1 - y) < 5
            and abs(x1 - x) < 1e-5
            and ty < 55
        ):
            bars[tx + a * x] = abs(e * (y1 - y)) / 2
    xticks = sorted(xticks)
    yticks = sorted(yticks, reverse=True)
    if len(xticks) != len(xlabels) or len(yticks) != len(ylabels):
        raise ValueError(f"Unexpected figure calibration {xticks}, {yticks}")
    sx = (xlabels[-1] - xlabels[0]) / (xticks[-1] - xticks[0])
    sy = (ylabels[-1] - ylabels[0]) / (yticks[-1] - yticks[0])
    for x, y in sorted(dots):
        radius = None
        if bars:
            key = min(bars, key=lambda v: abs(v - x))
            if abs(key - x) > 0.015:
                raise ValueError("Error bar missing from a splitting.")
            radius = bars[key] * abs(sy)
        yield (
            xlabels[0] + (x - xticks[0]) * sx,
            ylabels[0] + (y - yticks[0]) * sy,
            radius,
        )


def extract(pdf, out):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != PDF_SHA:
        raise ValueError("Use Kannan et al. arXiv:1912.12233v3.")
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        svg = Path(tmp) / "page.svg"
        subprocess.run(
            ["pdftocairo", "-f", "3", "-l", "3", "-svg", pdf, svg], check=True
        )
        root = ET.parse(svg)
    with out.open("w", newline="") as fp:
        table = csv.writer(fp)
        table.writerow(
            [
                "observable",
                "frequency_GHz",
                "value",
                "graphical_error_half_height",
                "unit",
            ]
        )
        for obs, group, color, xlabels, ylabels, count, unit in (
            (
                "decay",
                "source-8",
                "rgb(12.",
                (4.2, 4.4, 4.6, 4.8, 5.0),
                (0, 0.5, 1, 1.5),
                89,
                "1/us",
            ),
            (
                "splitting",
                "source-53",
                "rgb(83.",
                (4.4, 4.6, 4.8, 5.0),
                (0, 1, 2, 3),
                15,
                "MHz",
            ),
        ):
            result = list(
                _extract_figure(
                    root.find(f".//{{*}}g[@id='{group}']"), color, xlabels, ylabels
                )
            )
            if len(result) != count:
                raise ValueError(f"Expected {count} {obs} markers, found {len(result)}")
            for f, y, se in result:
                table.writerow(
                    [
                        obs,
                        f"{f:.8f}",
                        f"{y:.8f}",
                        "" if se is None else f"{se:.8f}",
                        unit,
                    ]
                )


def markers():
    with (HERE / "data/kannan_markers.csv").open() as fp:
        return list(csv.DictReader(fp))


def exchange_shape(f):
    phi = math.pi * f / (2 * F0)
    return (f / F0) ** 2 * (3 * math.sin(phi) + math.sin(3 * phi)) / 2


def forecast(weighted=False):
    rows = markers()
    moments = []
    norms = []
    for r in rows:
        if r["observable"] != "splitting":
            continue
        shape = exchange_shape(float(r["frequency_GHz"]))
        weight = float(r["graphical_error_half_height"]) ** -2 if weighted else 1.0
        moments.append(weight * shape * float(r["value"]))
        norms.append(weight * shape**2)
    coupling = sum(moments) / sum(norms)
    forecasts = []
    for r in rows:
        f = float(r["frequency_GHz"])
        if r["observable"] != "decay" or abs(f - F0) <= 0.01:
            continue
        rate = 2 * math.pi * coupling * (f / F0) ** 2
        theta = math.pi * f / F0
        # Square the finite sum of two contact amplitudes; the reference uses Eq. 4.
        re, im = rotation(
            Fraction(r["frequency_GHz"]) / (2 * Fraction("4.645")), bits=38
        )
        h = FLOOR + rate * float((1 + re) ** 2 + im**2)
        g = FLOOR + 2 * rate * (1 + math.cos(theta))
        forecasts.append((f, float(r["value"]), h, g))
    return coupling, forecasts


def sensitivity():
    cases = []
    for weighted in (False, True):
        coupling, rows = forecast(weighted)
        for floor in (FLOOR, 2 * math.pi * 0.03):
            errors = [local - y + floor - FLOOR for _, y, local, _ in rows]
            cases.append(
                {
                    "weight_by_plotted_splitting_error": weighted,
                    "coupling_MHz": coupling,
                    "floor_per_us": floor,
                    "held_out": len(rows),
                    "mean_signed_per_us": mean(errors),
                    "rms_per_us": math.sqrt(mean(e * e for e in errors)),
                }
            )
    return cases


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pdf", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--sensitivity", type=Path)
    args = p.parse_args()
    extract(args.pdf, args.out)
    if args.sensitivity:
        args.sensitivity.write_text(json.dumps(sensitivity(), indent=2) + "\n")
