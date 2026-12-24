"""Extract the two-day solar and quadrature measurements from the Eöt-Wash vector figure."""

import argparse
import csv
import hashlib
import re
import subprocess
from fractions import Fraction as F
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree.ElementTree import parse

from quantum.electron_current.field_analysis import decimal

HASH = "9dcc759804f70e3bdaf10fc6b72f806140f217fd2630aa873bb0b090d0d582be"
COLORS = {
    "rgb(0%, 44.709778%, 74.119568%)": 0,
    "rgb(92.939758%, 69.40918%, 12.548828%)": 180,
}


def extract(pdf, output):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != HASH:
        raise ValueError("Expected archived EP_SunFits.pdf")
    with TemporaryDirectory(dir=output.parent) as folder:
        svg = Path(folder) / "fits.svg"
        subprocess.run(["pdftocairo", "-svg", pdf, svg], check=True)
        paths = parse(svg).findall(".//{*}path")
    # Square plotting frame in original drawing units, calibrated by labeled
    # +/-25 axis ticks. Confirm both sets of borders exist in the source.
    borders = [
        p.get("d", "").strip()
        for p in paths
        if p.get("transform") == "matrix(0.75, 0, 0, 0.75, 0, 0)"
    ]
    for x in [81, 419]:
        assert f"M {x} 512 L {x} 171" in borders
    for y in [171, 512]:
        assert f"M 81 {y} L 419 {y}" in borders
    rows = []
    for p in paths:
        d = p.get("d", "")
        col = p.get("fill")
        if col not in COLORS or d.count("C") != 8:
            continue
        nums = list(map(F, re.findall(r"-?\d+(?:\.\d+)?", d)))
        x, y = nums[0] / F(".75"), nums[7] / F(".75")
        if 81 < x < 419 and 171 < y < 512:
            rows.append(
                [
                    COLORS[col],
                    decimal((x - 250) * 50 / 338, 5),
                    decimal((F("341.5") - y) * 50 / 341, 5),
                ]
            )
    assert len(rows) == 90 and sum(row[0] == 0 for row in rows) == 30
    with output.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["orientation_deg", "sun_fm_s2", "quadrature_fm_s2"])
        w.writerows(rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pdf", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    extract(a.pdf, a.output)
