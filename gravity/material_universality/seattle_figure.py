"""Recover the two-component, six-run reversal from the authors' Figure 2 artwork."""

import argparse
import csv
import re
import tarfile
from collections import defaultdict
from pathlib import Path


def extract(archive):
    with tarfile.open(archive) as source:
        artwork = source.extractfile("signal.eps").read().decode("ascii")
    segment = r"([0-9.]+)\s+([0-9.]+)\s+M\s+([0-9.]+)\s+([0-9.]+)\s+L"
    lines = [tuple(map(float, s)) for s in re.findall(segment, artwork)]
    columns = defaultdict(list)
    for x, y, xx, yy in lines:
        # The two pieces of each error bar meet the top and bottom of the marker.
        if x == xx and 7.5 < x < 23 and abs(yy - y) > 0.5:
            columns[x].append(sorted((y, yy)))
    bars = sorted((x, sorted(v)) for x, v in columns.items() if len(v) == 4)
    if len(bars) != 6:
        raise ValueError("Expected one pair of split error bars per run")
    # Each vertical axis has five labelled major ticks, spaced by ten units.
    ticks = sorted(y for x, y, xx, yy in lines if x == 5.75 and xx == 6.125 and y == yy)
    if len(ticks) != 10:
        raise ValueError("Expected five marked ticks on each vertical axis")
    rows = []
    for i, (_, pieces) in enumerate(bars, 1):
        row = {"run": i, "orientation": "Ti-Be" if i <= 4 else "Be-Ti"}
        for axis, pair, panel, zero in (
            ("west", pieces[:2], ticks[:5], 1),
            ("north", pieces[2:], ticks[5:], 2),
        ):
            (low, inside_low), (inside_high, high) = pair
            scale = 40 / (panel[-1] - panel[0])
            if abs(inside_high - inside_low - 0.4) > 0.002:
                raise ValueError("Cannot identify the marker gap")
            row[axis] = f"{((inside_high + inside_low) / 2 - panel[zero]) * scale:.4f}"
            row[axis + "_se"] = f"{(high - low) * scale / 2:.4f}"
        rows.append(row)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with args.output.open("w", newline="") as out:
        writer = csv.DictWriter(
            out,
            ["run", "orientation", "north", "north_se", "west", "west_se"],
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(extract(args.archive))
