"""Recover Grafe's absolute 30 eV measurements from Bartlett, Fig. 6.12, n=2 panel."""

import argparse
import csv
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ANGLES = tuple(range(12, 157, 12))
CSV = Path(__file__).parent / "data/grafe30.csv"


def interpolate(curve, x):
    for (a, y), (b, z) in zip(curve, curve[1:]):
        if a <= x <= b and b > a:
            return y + (x - a) * (z - y) / (b - a)
    raise ValueError(f"Outside drawn reference at {x}")


def recover(svg):
    paths = []
    for p in ET.parse(svg).findall(".//{*}path"):
        if "stroke" not in p.attrib:
            continue
        coords = list(map(float, re.findall(r"[-+]?[\d.]+", p.get("d", ""))))
        points = list(zip(coords[::2], coords[1::2], strict=True))
        if points and all(1835 < x < 3095 and 1325 < y < 2150 for x, y in points):
            paths.append((p.get("stroke"), float(p.get("stroke-width")), points))
    # Axis and selected plotting panel in the original vector drawing coordinates.
    black = "rgb(0%, 0%, 0%)"
    runs = [pts for color, _, pts in paths if color == black and len(pts) == 2]
    frame = [(a, b) for a, b in runs if b[0] - a[0] > 1000 and a[1] == b[1]]
    (x0, _), (x1, _) = frame[0]
    ticks = sorted(
        a[1]
        for a, b in runs
        if abs(a[0] - x0) < 0.1 and 52 < b[0] - a[0] < 54 and a[1] == b[1]
    )
    if len(frame) != 2 or len(ticks) != 5:
        raise ValueError("Missing axis or decade on the n=2 panel")
    step = (ticks[-1] - ticks[0]) / 4
    if max(abs(y - ticks[0] - i * step) for i, y in enumerate(ticks)) > 0.2:
        raise ArithmeticError("Log axis disagrees at an interior decade")

    def physical(y):
        return 10 ** (-3 + (y - ticks[0]) / step)

    curves = {}
    for color, width, pts in paths:
        if len(pts) > 130 and (color == black or "64.698792%" in color):
            key = (
                "pecs"
                if color == black
                else ("ccc_s" if physical(pts[0][1]) < 2 else "ccc_p")
            )
            if key in curves or any(b[0] <= a[0] for a, b in zip(pts, pts[1:])):
                raise ValueError("Ambiguous reference curve")
            curves[key] = (width, pts)
    if set(curves) != {"pecs", "ccc_s", "ccc_p"}:
        raise ValueError("Need the PECS sum and both CCC orbital curves")
    for angle in ANGLES:
        x = x0 + angle * (x1 - x0) / 180
        # The two stems start at the observed centre. Caps and triangles check identity.
        stems = [
            (a, b)
            for a, b in runs
            if abs(a[0] - x) < 0.13
            and a[0] == b[0]
            and ticks[0] + 55 < a[1] < ticks[-1]
        ]
        if len(stems) != 2 or stems[0][0] != stems[1][0]:
            raise ValueError(f"Ambiguous measurement at {angle} degrees")
        centre = stems[0][0][1]
        low, high = sorted(b[1] for _, b in stems)
        if not low < centre < high:
            raise ValueError("Inverted error bar")
        for y in (low, high):
            if not any(
                a[1] == b[1] == y
                and abs((a[0] + b[0]) / 2 - x) < 0.13
                and abs(abs(b[0] - a[0]) - 26.7) < 0.1
                for a, b in runs
            ):
                raise ValueError("Missing plotted error cap")
        marker = [
            pts
            for color, _, pts in paths
            if color == black
            and len(pts) == 4
            and pts[0] == pts[-1]
            and abs(sum(a[0] for a in pts[:3]) / 3 - x) < 0.13
        ]
        if len(marker) != 1 or abs(sum(a[1] for a in marker[0][:3]) / 3 - centre) > 0.3:
            raise ValueError("Measured triangle disagrees with error-bar stems")
        row = dict(
            angle_deg=angle,
            observed=physical(centre),
            lower=physical(low),
            upper=physical(high),
            lower_outer=physical(low - 2.3),
            lower_inner=physical(low + 2.3),
            upper_inner=physical(high - 2.3),
            upper_outer=physical(high + 2.3),
        )
        estimates = {}
        for name, (width, pts) in curves.items():
            # Include half the stroked curve in x and y, axis fit and vertex rounding.
            pad = width / 2 + 0.3
            a, b = x - pad, x + pad
            ys = [
                interpolate(pts, a),
                interpolate(pts, b),
                *[v for u, v in pts if a <= u <= b],
            ]
            estimates[name] = (
                physical(interpolate(pts, x)),
                physical(min(ys) - pad),
                physical(max(ys) + pad),
            )
        for k, parts in (("pecs", ("pecs",)), ("ccc", ("ccc_s", "ccc_p"))):
            for i, suffix in enumerate(("", "_low", "_high")):
                row[k + suffix] = sum(estimates[name][i] for name in parts)
        yield row


def readings():
    with CSV.open() as stream:
        return [
            {k: int(v) if k == "angle_deg" else float(v) for k, v in r.items()}
            for r in csv.DictReader(stream)
        ]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("svg", type=Path)
    points = list(recover(parser.parse_args().svg))
    w = csv.DictWriter(sys.stdout, points[0], lineterminator="\n")
    w.writeheader()
    w.writerows(points)
