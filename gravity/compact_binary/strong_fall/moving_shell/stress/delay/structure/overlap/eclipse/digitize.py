"""Read the 24 velocities and both confidence-bar ends in Burdge et al. Extended Data Fig. 4."""

import csv
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree import ElementTree


def velocities(pdf):
    with TemporaryDirectory() as work:
        fig = Path(work) / "velocities.svg"
        subprocess.run(["pdftocairo", "-f", "26", "-l", "26", "-svg", str(pdf), str(fig)], check=True)
        paths = ElementTree.parse(fig).findall(".//{*}path")
    ticks = defaultdict(set)
    vertical = defaultdict(list)
    markers = defaultdict(list)
    axes = defaultdict(set)
    for path in paths:
        width = path.get("stroke-width")
        if width not in ("5.0025", "30"):
            continue
        x, y, u, v = map(float, re.findall(r"[-.\d]+", path.get("d"))[:4])
        star = "primary" if y > 7000 else "secondary"
        if width == "5.0025":
            if y == v and 100 < abs(x - u) < 125 and min(x, u) < 2800:
                ticks[star].add(y)
            if x == u and 100 < abs(y - v) < 125:
                axes[star].add(x)
        elif path.get("fill") == "none" and x == u:
            vertical[star, x, y].append(v)
        elif path.get("fill") != "none":
            markers[star].append((u, y))  # diamond's bottom x and left-vertex y
    for star in ("primary", "secondary"):
        ticks_y = sorted(ticks[star])
        assert len(ticks_y) == 3
        low_tick, zero, high_tick = ticks_y
        scale = 1000 / (high_tick - low_tick)
        xs = sorted(axes[star])
        assert len(xs) == 10
        points = sorted(markers[star])
        assert len(points) == 12
        for i, (x, y) in enumerate(points):
            assert abs((x - xs[0]) / (xs[-1] - xs[0]) * 0.9 - i / 12) < 0.00003
            (ends,) = [
                ends
                for (owner, xx, yy), ends in vertical.items()
                if owner == star and abs(xx - x) < 0.25 and abs(yy - y) < 0.25
            ]
            assert len(ends) == 2 and min(ends) < y < max(ends)
            yield [
                star,
                i,
                *[f"{(v-zero)*scale:.4f}" for v in (y, min(ends), max(ends))],
                f"{x:.5f}",
                f"{y:.5f}",
            ]


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["star", "bin", "velocity", "low", "high", "figure_x", "figure_y"])
    writer.writerows(velocities(sys.argv[1]))
