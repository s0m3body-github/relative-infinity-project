"""Read the displayed annual fit and the 42 markers from the journal's vector Fig. 3."""

import argparse
import csv
import json
import re
import subprocess
from pathlib import Path
from xml.etree import ElementTree

import numpy as np


def numbers(path):
    return np.array([float(v) for v in re.findall(r"[-+]?[\d.]+(?:e[-+]?\d+)?", path)])


def coordinates(node):
    pairs = numbers(node.attrib["d"]).reshape(-1, 2)
    a, b, c, d, tx, ty = numbers(node.attrib["transform"])
    if b or c:
        raise ValueError("Rotated figure requires a new calibration")
    return pairs * np.array([a, d]) + np.array([tx, ty])


def measure(pdf, work, table):
    work.mkdir(parents=True, exist_ok=True)
    svg = work / "sr-fig.svg"
    subprocess.run(["pdftocairo", "-f", "5", "-l", "5", "-svg", pdf, svg], check=True)
    paths = list(
        ElementTree.parse(svg).getroot().iter("{http://www.w3.org/2000/svg}path")
    )
    with table.open() as stream:
        rows = list(csv.DictReader(stream))
    cal = []
    for color, clock in (("rgb(21", "CSF2"), ("rgb(74", "CSF1")):
        marks = [
            p
            for p in paths
            if p.get("stroke-width") == "0.289"
            and p.get("stroke", "").startswith(color)
        ]
        epochs = [r for r in rows if r["fountain"] == clock]
        # The last symbol of each colour belongs to the figure legend.
        for point, row in zip(marks[:-1], epochs, strict=True):
            xy = coordinates(point)
            center = (xy.max(axis=0) + xy.min(axis=0)) / 2
            cal.append([*center, float(row["mjd"]), float(row["published_offset_Hz"])])
    cal = np.array(cal)
    xt = np.polyfit(cal[:, 0], cal[:, 2], 1)
    yf = np.polyfit(cal[:, 1], cal[:, 3], 1)
    (line,) = [
        p
        for p in paths
        if p.get("stroke") == "rgb(0%, 0%, 100%)" and len(p.get("d", "")) > 600
    ]
    xy = coordinates(line)
    x = np.polyval(xt, xy[:, 0])
    y = (np.polyval(yf, xy[:, 1]) - 873) * 1e18 / 429228004229873
    t = np.linspace(x.min(), x.max(), 1000)
    design = np.column_stack(
        [np.cos(2 * np.pi * (t - 58121.23264) / 365.260), np.ones(len(t))]
    )
    coef = np.linalg.lstsq(design, np.interp(t, x, y), rcond=None)[0]
    return {
        "markers": len(cal),
        "curve_amplitude_1e18": coef[0],
        "max_marker_date_error_days": float(
            max(abs(np.polyval(xt, cal[:, 0]) - cal[:, 2]))
        ),
        "max_marker_frequency_error_Hz": float(
            max(abs(np.polyval(yf, cal[:, 1]) - cal[:, 3]))
        ),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("journal_pdf", type=Path)
    p.add_argument("work", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    result = measure(
        a.journal_pdf, a.work, Path(__file__).with_name("ptb-strontium.csv")
    )
    a.output.write_text(json.dumps(result, indent=2) + "\n")
