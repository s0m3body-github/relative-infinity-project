"""Rebuild both small measurement tables from the specified primary sources."""

import argparse
import csv
import hashlib
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET


def verify(path, digest):
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Source revision mismatch: {path}")


def write(path, header, rows):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def membrane(path, out):
    verify(path, "9f8ae9861574e5fcca495eb11d188cf76a156d9acc84c210dc487fc49a9318c4")
    with TemporaryDirectory() as tmp:
        svg = Path(tmp) / "figure.svg"
        subprocess.run(
            ["pdftocairo", "-f", "8", "-l", "8", "-svg", path, svg], check=True
        )
        paths = ET.parse(svg).findall(".//{http://www.w3.org/2000/svg}path")

    # Untransformed PDF page points. Tick coordinates are from the black axes,
    # transformed by the SVG's matrix into the same space as the colored dots.
    def page_y(axis_y):
        return 252.23 - 0.058333 * axis_y

    x0 = 78.508 + 0.058333 * 1962.530322
    x_step = 0.058333 * (3169.032752 - 755.960927) / 40
    axes = (
        (
            "mechanical_Hz",
            "rgb(19.993591%, 50.193787%, 10.205078%)",
            page_y(3291.640238),
            page_y(2058.351941),
            -100,
            79,
        ),
        (
            "cavity_MHz",
            "rgb(74.804688%, 0%, 0%)",
            page_y(1723.595563),
            page_y(455.016886),
            -30,
            84,
        ),
    )
    records = []
    for channel, color, zero, bottom, value, count in axes:
        markers = []
        for elem in paths:
            data = elem.get("d", "")
            if elem.get("fill") != color or data.count("M") != 1:
                continue  # omit the second path outlining the very same marker
            numbers = [float(n) for n in re.findall(r"-?\d+(?:\.\d+)?", data)]
            xs, ys = numbers[::2], numbers[1::2]
            assert 3.48 < max(xs) - min(xs) < 3.52
            x = ((max(xs) + min(xs)) / 2 - x0) / x_step
            y = (max(ys) + min(ys)) / 2
            assert abs(x - round(x)) < 0.004
            markers.append((round(x), (y - zero) * value / (bottom - zero)))
        assert len(markers) == count
        # The repeated turning-point markers separate the plotted passes.
        leg = 0
        previous = None
        for v, shift in markers:
            if v == previous and v in (20, 0, -20):
                leg += 1
            records.append((channel, leg + 1, v, f"{shift:.5f}"))
            previous = v
        assert leg == 3
    write(out / "membrane.csv", ["channel", "plot_pass", "bias_V", "shift"], records)


def beam(path, out):
    from openpyxl import load_workbook

    verify(path, "5fac2920844b81610149994874e54b8280263293c8bfcb9784ec74c118f23765")
    ws = load_workbook(path, data_only=True, read_only=True).active
    rows = list(ws.values)[1:]
    assert len(rows) == 18 and len(set(r[0] for r in rows)) == 18
    write(
        out / "beams.csv",
        [
            "run",
            "distance_mm",
            "ratio_ppb",
            "ratio_std_ppb",
            "apparatus_ratio_ppb",
            "apparatus_expanded_unc_ppb",
            "phase_deg",
            "phase_std_deg",
        ],
        ([r[i] for i in (0, 1, 2, 3, 5, 6, 7, 8)] for r in rows),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    parser.add_argument("xlsx", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    membrane(args.pdf, args.out)
    beam(args.xlsx, args.out)
