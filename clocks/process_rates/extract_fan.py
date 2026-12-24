"""Recover the plotted observations from the hash-identified public Fan thesis PDF."""

import argparse
import csv
import hashlib
import re
import subprocess
import tempfile
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from xml.etree import ElementTree as ET

SOURCE_SHA = "6b8850fd7271791629f74a36d760fe7584b91e3ad9ec7dd7f744e4dd56c6903f"
LINE = re.compile(r"M ([-.\d]+) ([-.\d]+) L ([-.\d]+) ([-.\d]+)\s*")


def fixed(v):
    n = round(v * 10000)
    return f'{"-" if n < 0 else ""}{abs(n)//10000}.{abs(n)%10000:04d}'


def panel_points(paths, xmax, ymin=-2, ymax=2):
    grid = [LINE.fullmatch(p.get("d", "")) for p in paths if p.get("stroke-dasharray")]
    vertical, horizontal = set(), set()
    for m in grid:
        x, y, x1, y1 = map(F, m.groups())
        if x == x1:
            vertical.add(x)
        if y == y1:
            horizontal.add(y)
    xmin0, xmax0 = min(vertical), max(vertical)
    ymin0, ymax0 = min(horizontal), max(horizontal)

    def data_y(v):
        return ymin + (ymax - ymin) * (v - ymin0) / (ymax0 - ymin0)

    bars = defaultdict(list)
    for p in paths:
        m = LINE.fullmatch(p.get("d", ""))
        if m and p.get("stroke") == "rgb(0%, 0%, 0%)":
            x, y, x1, y1 = map(F, m.groups())
            if x == x1 and y != y1:
                bars[x, y].append(y1)
    result = []
    for (x, y), ends in bars.items():
        if len(ends) == 2 and min(ends) < y < max(ends):
            assert abs(sum(ends) - 2 * y) < F("0.02")  # native drawing units
            result.append(
                (
                    fixed(xmax * (x - xmin0) / (xmax0 - xmin0)),
                    fixed(data_y(y)),
                    fixed((data_y(max(ends)) - data_y(min(ends))) / 2),
                )
            )
    return result


def main(pdf, out):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != SOURCE_SHA:
        raise ValueError("PDF differs from the source edition used for this extraction.")
    power_rows = []
    peaks = {}
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        for page, xmax, xpeak, drive in [
            (159, 100, F("0.5"), "cyclotron"),
            (161, 120, None, "anomaly"),
            (163, 30, F(1), "anomaly"),
        ]:
            svg = Path(tmp) / "page.svg"
            subprocess.run(
                ["pdftocairo", "-f", str(page), "-l", str(page), "-svg", pdf, svg], check=True
            )
            plots = defaultdict(list)
            for path in ET.parse(svg).getroot().findall(".//{*}path"):
                if path.get("transform") and path.get("stroke-width"):
                    plots[path.get("transform")].append(path)
            data_groups = [g for g in plots.values() if any(p.get("stroke-dasharray") for p in g)]
            groups = sorted(
                data_groups, key=lambda g: F(g[0].get("transform").split(",")[-1].rstrip(")"))
            )
            if page == 161:
                assert len(groups) == 1
                axial = panel_points(groups[0], xmax, 0, 140)
                assert len(axial) == 11
                continue
            assert len(groups) == 2
            powers = panel_points(groups[0], xmax)
            assert len(powers) == (4 if page == 159 else 7)
            power_rows += [(drive, *p) for p in sorted(powers, key=lambda r: F(r[0]))]
            samples = panel_points(groups[1], xpeak)
            peaks[drive] = {(y, s): x for x, y, s in samples}
            assert len(samples) == len(peaks[drive]) == 15
    # Match on the ordinate AND the plotted uncertainty, never on point order.
    assert peaks["cyclotron"].keys() == peaks["anomaly"].keys()
    paired = [(x, peaks["anomaly"][y, s], y, s) for (y, s), x in peaks["cyclotron"].items()]
    for name, header, rows in [
        (
            "fan_axial",
            "relative_power shift_ppb plotted_error_ppb",
            sorted(axial, key=lambda r: F(r[0])),
        ),
        ("fan_power", "drive relative_power shift_ppb plotted_error_ppb", power_rows),
        (
            "fan_peaks",
            "p_c p_a g2_offset_ppt plotted_error_ppt",
            sorted(paired, key=lambda r: F(r[0])),
        ),
    ]:
        with (out / (name + ".csv")).open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_pdf", type=Path)
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()
    main(args.source_pdf, args.output_directory)
