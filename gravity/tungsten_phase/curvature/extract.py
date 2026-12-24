"""Recover the calculated axial field and cloud markers from Rosi et al., Fig. 1b."""

import argparse
import csv
import hashlib
import re
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET

PDF_SHA256 = "75dedb24014c9426b8f6242b319a75f734b3cd4aee6141e1a436c90f402ea208"

# Page points at the centers of the printed tick marks, in Poppler's upright SVG.
X_ZERO = 517.455078
X_PER_MICRO = (562.626953 - 472.287109) / 3
Y_ZERO = 214.990234
Y_PER_METRE = Y_ZERO - 82.462891


def outlines(path):
    """Flatten the small cubic round caps of each filled curve outline."""
    parts = []
    for subpath in path.split("M")[1:]:
        tokens = iter(re.findall(r"[LCZ]|[-+]?\d+(?:\.\d+)?", subpath))

        def point():
            return float(next(tokens)), float(next(tokens))

        points = [point()]
        for operation in tokens:
            if operation == "L":
                points.append(point())
            elif operation == "C":
                a, b, c, d = points[-1], point(), point(), point()
                for step in range(1, 9):
                    t = step / 8
                    s = 1 - t
                    points.append(
                        tuple(
                            s**3 * a[i]
                            + 3 * s * s * t * b[i]
                            + 3 * s * t * t * c[i]
                            + t**3 * d[i]
                            for i in (0, 1)
                        )
                    )
            elif operation != "Z":
                raise ValueError(f"Unexpected SVG path command {operation}")
        parts.append([*points, points[0]])
    return parts


def extract(pdf, out):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != PDF_SHA256:
        raise ValueError("Expected the archived arXiv:1501.01500 PDF")
    with TemporaryDirectory() as temp:
        svg = Path(temp, "page.svg")
        subprocess.run(
            ["pdftocairo", "-f", "2", "-l", "2", "-svg", pdf, svg], check=True
        )
        paths = ET.parse(svg).findall(".//{*}path")
    # The plotted field is split at the three regions highlighted in red.
    (red,) = [
        p
        for p in paths
        if p.get("fill", "").startswith("rgb(93.") and p.get("d", "").count("L") > 500
    ]
    (black,) = [
        p
        for p in paths
        if p.get("fill", "").startswith("rgb(6.") and p.get("d", "").count("L") > 900
    ]
    segments, gaps = outlines(red.get("d")), outlines(black.get("d"))
    if (len(segments), len(gaps)) != (3, 4):
        raise ValueError("Expected three marked and four unmarked parts of the field")
    edges = [(p, q) for poly in segments + gaps for p, q in zip(poly, poly[1:])]
    out.mkdir(parents=True, exist_ok=True)
    with (out / "field.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["z_m", "az_micro_m_s2"])
        for millimetres in range(4, 998, 2):
            z = millimetres / 1000
            y = Y_ZERO - Y_PER_METRE * z
            xs = [
                x0 + (x1 - x0) * (y - y0) / (y1 - y0)
                for (x0, y0), (x1, y1) in edges
                if min(y0, y1) <= y < max(y0, y1)
            ]
            center = (min(xs) + max(xs)) / 2
            writer.writerow([f"{z:.3f}", f"{(center - X_ZERO) / X_PER_MICRO:.8f}"])
    # Take the middle of the two colored edges at each junction. These are
    # figure coordinates and have no surveyed-height uncertainty attached.
    red_ranges = sorted((min(y for _, y in p), max(y for _, y in p)) for p in segments)
    black_ranges = sorted((min(y for _, y in p), max(y for _, y in p)) for p in gaps)
    with (out / "cloud_marks.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["cloud", "bottom_m", "top_m"])
        for i, name in zip((2, 1, 0), ("lower", "middle", "upper"), strict=True):
            top = (red_ranges[i][0] + black_ranges[i][1]) / 2
            bottom = (red_ranges[i][1] + black_ranges[i + 1][0]) / 2
            writer.writerow(
                [
                    name,
                    f"{(Y_ZERO - bottom) / Y_PER_METRE:.7f}",
                    f"{(Y_ZERO - top) / Y_PER_METRE:.7f}",
                ]
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    extract(args.pdf, args.output)
