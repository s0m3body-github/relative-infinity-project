"""Recover Williams et al. (2006) Fig. 2(a) and the 19.6 eV marks in Fig. 5."""

import argparse
from bisect import bisect_right
import csv
from pathlib import Path
import re
from xml.etree import ElementTree as ET

from ..material_channels.figure import total_observations

HERE = Path(__file__).parent
TICKS = (625.40625, 657.78125, 690.183594, 722.554688)


def ordinate(y):
    i = max(0, min(len(TICKS) - 2, bisect_right(TICKS, y) - 1))
    return 10 ** (i - 3 + (y - TICKS[i]) / (TICKS[i + 1] - TICKS[i]))


def trace(path, x):
    xy = [
        tuple(map(float, s))
        for s in re.findall(r"[ML] ([\d.]+) ([\d.]+)", path.get("d"))
    ]
    i = bisect_right([a for a, _ in xy], x)
    if not 0 < i < len(xy):
        raise ValueError("Angle outside the published curve")
    (a, c), (b, d) = xy[i - 1 : i + 1]
    return c + (d - c) * (x - a) / (b - a)


def angular(svg):
    paths = [
        p for p in ET.parse(svg).iter() if p.tag.endswith("path") and p.get("stroke")
    ]
    if any(str(t) not in paths[27].get("d") for t in TICKS):
        raise ValueError("Unexpected Figure 2 logarithmic axis")
    for orbital, bars, pecs, ccc, wang in (
        ("3s", 23, 9, 6, 1),
        ("3p", 16, 8, 5, 2),
        ("3d", 10, 7, 4, 3),
    ):
        vertical = {}
        for a, b, c, d in re.findall(
            r"M ([\d.]+) ([\d.]+) L ([\d.]+) ([\d.]+)", paths[bars].get("d")
        ):
            if a == c:
                vertical.setdefault((float(a), float(b)), []).append(float(d))
        for (x, y), ends in vertical.items():
            angle = (x - 130.953125) * 180 / (256.433594 - 130.953125)
            if (
                len(ends) != 2
                or not min(ends) < y < max(ends)
                or abs(angle - round(angle)) > 0.04
            ):
                raise ValueError("Ambiguous experimental bar")
            curves = {}
            for name, idx in (("pecs", pecs), ("ccc", ccc), ("wang", wang)):
                line = trace(paths[idx], x)
                half = float(paths[idx].get("stroke-width")) / 2
                curves[name] = ordinate(line)
                curves[name + "_line_low"] = ordinate(line - half)
                curves[name + "_line_high"] = ordinate(line + half)
            yield dict(
                orbital=orbital,
                angle_deg=round(angle),
                observed=ordinate(y),
                lower=ordinate(min(ends)),
                upper=ordinate(max(ends)),
                **curves,
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("figure2", type=Path)
    p.add_argument("figure5", type=Path)
    args = p.parse_args()
    for name, rows in (
        ("angular", list(angular(args.figure2))),
        ("totals", list(total_observations(args.figure5, 19.6))),
    ):
        with (HERE / f"williams19-{name}.csv").open("w") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
