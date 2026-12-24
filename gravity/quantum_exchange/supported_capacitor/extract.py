"""Room-temperature static tuning and laser amplitudes from Figs. 3 and 4."""

import argparse
import re
import subprocess
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET

from ..measured_response.extract import verify, write

DIGEST = "9f8ae9861574e5fcca495eb11d188cf76a156d9acc84c210dc487fc49a9318c4"


def points(pdf, page):
    with TemporaryDirectory() as temp:
        svg = Path(temp) / "page.svg"
        subprocess.run(
            ["pdftocairo", "-f", str(page), "-l", str(page), "-svg", pdf, svg],
            check=True,
        )
        paths = ET.parse(svg).findall(".//{*}path")
    colors = defaultdict(list)
    for el in paths:
        color = el.get("fill", "")
        d = el.get("d", "")
        if (
            not color.startswith("rgb(")
            or d.count("M") != 1
            or "C" not in d
            or el.get("transform")
        ):
            continue
        vals = [float(t) for t in re.findall(r"-?\d+(?:\.\d+)?", d)]
        x, y = vals[::2], vals[1::2]
        if not (2 < max(x) - min(x) < 4 and 2 < max(y) - min(y) < 4):
            continue
        colors[color].append(((max(x) + min(x)) / 2, (max(y) + min(y)) / 2))
    return colors


def run(pdf, out):
    verify(pdf, DIGEST)
    out.mkdir(parents=True, exist_ok=True)
    warm = points(pdf, 4)["rgb(19.999695%, 50.19989%, 10.198975%)"]
    assert len(warm) == 13
    rows = []
    for x, y in warm:
        v = 30 + (x - 538.12816) * 10 / (91.162313 * 0.57893)
        assert abs(v - round(v * 2) / 2) < 0.003
        shift = -(y - 64.372252) * 50 / (44.355155 * 0.57893)
        rows.append((round(v * 2) / 2, round(shift, 5)))
    write(out / "warm_static.csv", ["bias_V", "shift_Hz"], rows)
    colors = [c for c in points(pdf, 5).values() if len(c) == 71]
    assert len(colors) == 20
    rows = []
    for i, trace in enumerate(colors, 1):
        for x, y in trace:
            f = 1940 + ((x - 329.269) / 0.056107 - 1062.154121) * 10 / 900.274809
            amp = ((215.398 - y) / 0.056107 - 500.013367) * 200 / 638.637448
            rows.append((i / 4, round(f, 5), round(amp, 5)))
    write(out / "warm_driven.csv", ["drive_V", "frequency_Hz", "amplitude_nm"], rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pdf", type=Path)
    p.add_argument("--out", type=Path, default=Path("build/supported-capacitor"))
    args = p.parse_args()
    run(args.pdf, args.out)
