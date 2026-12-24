"""Recover all Fig. 5 collective coupling markers from Fink et al., arXiv:0812.2651v2."""

import argparse
import csv
import hashlib
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

PDF_SHA = "830655bcf8c7d94d38f10b05074b0e475f2ca46566cad4f121ac7c3beab9abd0"
SOURCE = "https://doi.org/10.1103/PhysRevLett.103.083601"
CALIBRATIONS = (F("83.7"), F("-85.7"), F("85.1"))


def markers(pdf, out):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != PDF_SHA:
        raise ValueError("Use the identified four-page arXiv PDF.")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        svg = Path(tmp) / "page.svg"
        subprocess.run(
            ["pdftocairo", "-f", "4", "-l", "4", "-svg", pdf, svg], check=True
        )
        paths = ET.parse(svg).findall(".//{*}path")
    ticks, centres = [], []
    for p in paths:
        color = p.get("fill", "")
        if color.startswith("rgb(24.") and not p.get("transform"):
            # The first move is the rightmost point of each blue filled circle.
            m = re.match(r"M ([\d.]+) ([\d.]+) C", p.get("d", ""))
            centres.append(tuple(map(F, m.groups())))
        if p.get("transform") != "matrix(0.1, 0, 0, -0.1, 0, 792)":
            continue
        line = re.fullmatch(
            r"M ([\d.]+) ([\d.]+) L ([\d.]+) ([\d.]+)\s*", p.get("d", "")
        )
        if line:
            x, y, x2, y2 = map(F, line.groups())
            if 1398 <= x < 1399 and y == y2 and 13 < x2 - x < 15:
                ticks.append(792 - y / 10)
    ticks.sort(reverse=True)
    if len(ticks) != 4 or len(centres) != 12:
        raise ArithmeticError(
            "The expected four labelled ticks and twelve markers were not recovered."
        )
    xgroups = sorted({x for x, _ in centres})
    assert len(xgroups) == 3
    counts = Counter()
    with out.open("w", newline="") as fp:
        table = csv.writer(fp)
        table.writerow(
            [
                "qubits",
                "marker_within_group",
                "svg_right_x_pt",
                "svg_center_y_pt",
                "coupling_MHz",
            ]
        )
        for x, y in centres:
            n = xgroups.index(x) + 1
            counts[n] += 1
            mhz = 150 * (ticks[0] - y) / (ticks[0] - ticks[-1])
            table.writerow(
                [
                    n,
                    counts[n],
                    f"{float(x):.6f}",
                    f"{float(y):.6f}",
                    f"{float(mhz):.6f}",
                ]
            )
    assert counts == {1: 3, 2: 6, 3: 3}
    print("Vertical ticks for 0,50,100,150 MHz (SVG points)", [float(v) for v in ticks])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    markers(args.pdf, args.out)
