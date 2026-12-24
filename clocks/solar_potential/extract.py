"""Read the plotted E3/E2 data from the original Filzinger et al. vector figure."""

import argparse
import csv
import hashlib
import re
import subprocess
import tempfile
from fractions import Fraction as F
from pathlib import Path
from xml.etree import ElementTree as ET

HASH = "65a416b335b7886443ccc0bab44b1f0ec8b490fd752d377817f02390cb70e8a5"
NUMBER = re.compile(r"-?\d+(?:\.\d+)?")
BLACK = "rgb(0%, 0%, 0%)"


def numbers(s):
    return list(map(F, NUMBER.findall(s)))


def rounded(value):
    n = round(value * 100)
    return f'{"-" if n<0 else ""}{abs(n)//100}.{abs(n)%100:02d}'


def extract(pdf, csv_path):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != HASH:
        raise ValueError("Expected supp_figure1.pdf from arXiv:2301.03433.")
    with tempfile.TemporaryDirectory(dir=csv_path.parent) as tmp:
        svg = Path(tmp) / "figure.svg"
        subprocess.run(["pdftocairo", "-svg", pdf, svg], check=True)
        paths = ET.parse(svg).getroot().findall(".//{*}path")
    centers = []
    ticks_x, ticks_y = [], []
    all_caps = {"total": [], "stat": []}
    for p in paths:
        d = p.get("d", "")
        stroke = p.get("stroke", "")
        if (
            p.get("fill") == BLACK
            and p.get("fill-rule") == "evenodd"
            and d.count("C") == 4
        ):
            coords = numbers(d)
            centers.append((coords[6], coords[1]))
        if not stroke or d.count("L") != 1 or d.count("M") != 1 or "C" in d:
            continue
        aa, b, c, dd, dx, dy = numbers(p.get("transform"))
        x, y, xx, yy = numbers(d)
        x1, y1 = aa * x + c * y + dx, b * x + dd * y + dy
        x2, y2 = aa * xx + c * yy + dx, b * xx + dd * yy + dy
        if stroke == BLACK and p.get("stroke-width") in ("1.5602", "1.5599"):
            if x1 == x2 and 8 < abs(y1 - y2) < 9:
                ticks_x.append(x1)
            if y1 == y2 and 7 < abs(x1 - x2) < 9:
                ticks_y.append(y1)
        if stroke.startswith("rgb(16.862") or stroke.startswith("rgb(53.726"):
            if y1 == y2:
                kind = "total" if stroke.startswith("rgb(16.862") else "stat"
                all_caps[kind].append(((x1 + x2) / 2, y1))
    assert len(centers) == 69 and len(ticks_x) == 5 and len(ticks_y) == 4
    # Labelled major ticks are 57500..59500 MJD and 300..450 in absolute ratio units.
    xlo, xhi = min(ticks_x), max(ticks_x)
    ytop, ybottom = min(ticks_y), max(ticks_y)
    yscale = F(150) / (ybottom - ytop)
    errors = {}
    for kind, caps in all_caps.items():
        grouped = [[] for _ in centers]
        for xpos, ypos in caps:
            index = min(range(len(centers)), key=lambda i: abs(centers[i][0] - xpos))
            assert abs(centers[index][0] - xpos) < F("0.11")
            grouped[index].append(ypos - centers[index][1])
        errors[kind] = []
        for offsets in grouped:
            assert len(offsets) in (1, 2)
            if len(offsets) == 2:
                assert min(offsets) < 0 < max(offsets) and abs(sum(offsets)) < F("0.24")
            errors[kind].append(
                (sum(map(abs, offsets)) * yscale / len(offsets), len(offsets))
            )
    with csv_path.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow("mjd ratio_offset_e18 stat_e18 total_e18 total_caps".split())
        for i, (x, y) in enumerate(centers):
            mjd = 57500 + 2000 * (x - xlo) / (xhi - xlo)
            offset = 300 + (ybottom - y) * yscale
            stat = errors["stat"][i][0]
            total, n = errors["total"][i]
            assert total >= stat > 0
            writer.writerow([*map(rounded, (mjd, offset, stat, total)), n])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    parser.add_argument("csv_path", type=Path)
    args = parser.parse_args()
    extract(args.pdf, args.csv_path)
