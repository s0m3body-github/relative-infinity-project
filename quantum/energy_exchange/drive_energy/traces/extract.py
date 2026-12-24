"""Decode the measured marker centers in Stevens et al. Figs. 2 and S1."""

import argparse
import csv
import hashlib
import re
import subprocess
import tempfile
from pathlib import Path
from xml.etree import ElementTree

from ..extract import SHA256

HERE = Path(__file__).resolve().parent
NUMBER = re.compile(r"-?\d+(?:\.\d+)?(?:e[-+]?\d+)?")
COLORS = {
    "rgb(50.195312%, 50.195312%, 50.195312%)": "all",
    "rgb(9.803772%, 50.979614%, 76.861572%)": "g",
    "rgb(100%, 34.901428%, 36.862183%)": "e",
}
# Labeled ticks before the panel-to-SVG transform. Fields are angle/pi,
# x at 0 and 400 ns, y at two labeled photon/ns ticks, the two tick values,
# then lower and upper y limits of the frame in plotting coordinates.
MAIN = [
    (
        2.6,
        39.004407,
        212.08864,
        141.785737,
        190.734617,
        0.98,
        1.02,
        127.439723,
        213.838146,
    ),
    (
        1.8,
        39.004407,
        212.08864,
        89.349385,
        113.823825,
        0.46,
        0.48,
        66.960438,
        127.439723,
    ),
    (1.0, 39.004407, 212.08864, 40.268463, 64.742903, 0.14, 0.16, 32.400292, 66.960438),
]
S1_TICKS = [
    (466.67903, 567.07983, 0.020, 0.023),
    (469.72263, 575.88159, 0.0475, 0.055),
    (461.34483, 578.52022, 0.085, 0.100),
    (249.07120, 348.33935, 0.13, 0.15),
    (257.86030, 361.13385, 0.19, 0.22),
    (262.71361, 364.08887, 0.26, 0.30),
    (72.69432, 189.59130, 0.34, 0.40),
    (60.41869, 184.26342, 0.42, 0.50),
    (72.87783, 167.53945, 0.525, 0.600),
]


def panels(figure):
    if figure == "2":
        return MAIN, (1.005833, 0.88138, 218.171299)
    columns = [
        (57.063054, 210.280736),
        (263.306431, 416.517786),
        (469.543481, 622.754836),
    ]
    bottoms = [437.945181, 244.388739, 50.838625]
    return [
        (
            round(0.4 + 0.2 * i, 1),
            *columns[i % 3],
            *ticks,
            bottoms[i // 3],
            bottoms[i // 3] + 145.59,
        )
        for i, ticks in enumerate(S1_TICKS)
    ], (0.61733, 0.99199, 400.681105)


def extract_page(pdf, page, figure, svg):
    subprocess.run(
        ["pdftocairo", "-f", str(page), "-l", str(page), "-svg", pdf, svg], check=True
    )
    grid, (scale, tx, ty) = panels(figure)
    rows = []
    for path in ElementTree.parse(svg).findall(".//{*}path"):
        label = COLORS.get(path.get("fill"))
        d = path.get("d", "")
        if not label or d.count("C") != 8:
            continue
        nums = list(map(float, NUMBER.findall(d)))
        xs, ys = nums[::2], nums[1::2]
        x, y = (min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2
        if path.get("transform"):
            a, b, c, f, dx, dy = map(float, NUMBER.findall(path.get("transform")))
            x, y = a * x + c * y + dx, b * x + f * y + dy
        x, y = (x - tx) / scale, (ty - y) / scale
        matches = [p for p in grid if p[1] <= x <= p[2] and p[-2] <= y <= p[-1]]
        if len(matches) != 1:
            # Poppler can retain the path of a partially clipped point.
            if matches:
                raise ValueError("Ambiguous panel")
            continue
        angle, x0, x1, y0, y1, lo, hi, _, _ = matches[0]
        t = (x - x0) * 400 / (x1 - x0)
        flux = lo + (y - y0) * (hi - lo) / (y1 - y0)
        rows.append((figure, angle, label, t, flux))
    return rows


def extract(pdf, output):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != SHA256:
        raise ValueError("Expected the archived arXiv v2 PDF")
    with tempfile.TemporaryDirectory() as tmp:
        svg = Path(tmp) / "page.svg"
        rows = extract_page(pdf, 3, "2", svg) + extract_page(pdf, 9, "S1", svg)
    if len(rows) != 1284 or sum(r[0] == "2" for r in rows) != 317:
        raise ValueError("Unexpected number of visible vector centers")
    with output.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(("figure", "angle_pi", "branch", "time_ns", "photons_per_ns"))
        for figure, ang, branch, t, y in sorted(rows):
            w.writerow((figure, f"{ang:.1f}", branch, f"{t:.4f}", f"{y:.8f}"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    parser.add_argument("--out", type=Path, default=HERE / "measurements.csv")
    args = parser.parse_args()
    extract(args.pdf, args.out)
