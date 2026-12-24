"""Read the experimental marks, statistical bars and three theory curves in Figure 1."""

import argparse
from bisect import bisect_right
import csv
from pathlib import Path
import re
from xml.etree import ElementTree as ET

FIELDS = ("orbital", "angle_deg", "observed", "lower", "upper", "pecs", "ccc", "wang")
# Major tick centres in original PDF points. The labelled upper decade is 10^0.
TICKS = (609.933594, 633.503906, 657.070312, 680.640625, 704.210938, 727.78125)


def cross_section(y):
    i = max(0, min(len(TICKS) - 2, bisect_right(TICKS, y) - 1))
    return 10 ** (i - 5 + (y - TICKS[i]) / (TICKS[i + 1] - TICKS[i]))


def trace(path, x):
    coordinates = re.findall(r"[ML] ([\d.]+) ([\d.]+)", path.get("d"))
    points = [(float(a), float(b)) for a, b in coordinates]
    i = bisect_right([a for a, _ in points], x)
    (a, c), (b, d) = points[i - 1 : i + 1]
    return cross_section(c + (d - c) * (x - a) / (b - a))


def observations(svg):
    paths = [
        e for e in ET.parse(svg).iter() if e.tag.endswith("path") and e.get("stroke")
    ]
    if len(paths) != 40 or any(str(t) not in paths[31].get("d") for t in TICKS):
        raise ValueError("Unexpected Figure 1 axes or vector paths")
    for band, (state, index) in enumerate((("3s", 1), ("3p", 7), ("3d", 15))):
        vertical = {}
        for x, y, u, v in re.findall(
            r"M ([\d.]+) ([\d.]+) L ([\d.]+) ([\d.]+)", paths[index].get("d")
        ):
            if x == u:
                vertical.setdefault((float(x), float(y)), []).append(float(v))
        for (x, y), ends in vertical.items():
            angle = (x - 187.574219) * 180 / (336.59375 - 187.574219)
            if (
                len(ends) != 2
                or not min(ends) < y < max(ends)
                or abs(angle - round(angle)) > 0.04
            ):
                raise ValueError("Ambiguous measurement or error bar")
            yield (
                state,
                round(angle),
                cross_section(y),
                cross_section(min(ends)),
                cross_section(max(ends)),
                *(trace(paths[base + band], x) for base in (21, 24, 27)),
            )


def total_observations(svg, energy=54.4):
    """Read the circles, PECS crosses and CCC pluses at the specified Fig. 5 energy."""
    x_expected = {54.4: 281.2, 19.6: 203.0625}[energy]
    paths = [
        e for e in ET.parse(svg).iter() if e.tag.endswith("path") and e.get("stroke")
    ]

    def segments(i):
        return [
            tuple(map(float, v))
            for v in re.findall(
                r"M ([\d.]+) ([\d.]+) L ([\d.]+) ([\d.]+)", paths[i].get("d")
            )
        ]

    for label, bars, ecs, ccc, axis, ticks, start, step in (
        ("3s", 1, 14, 15, 16, (689.632812, 710.640625, 731.652344), 0.0, 0.05),
        (
            "3p",
            21,
            34,
            35,
            36,
            (627.539062, 641.921875, 656.300781, 670.679688),
            0.1,
            0.1,
        ),
        ("3d", 40, 53, 54, 56, (565.449219, 584.972656, 604.46875), 0.0, 0.05),
    ):
        if any(str(v) not in paths[axis].get("d") for v in ticks):
            raise ValueError("Missing axis ticks on total-cross-section plot")

        def value(y):
            i = max(0, min(len(ticks) - 2, bisect_right(ticks, y) - 1))
            return start + step * (i + (y - ticks[i]) / (ticks[i + 1] - ticks[i]))

        bars_at_energy = [s for s in segments(bars) if s[0] == s[2] and abs(s[0]-x_expected) < 0.1]
        (x, y, _, hi), (xx, yy, _, lo) = bars_at_energy
        if not (x == xx and y == yy and lo < y < hi):
            raise ValueError(f"Ambiguous {energy} eV total")
        def mark(index):
            rows = [s for s in segments(index) if abs((s[0]+s[2])/2-x_expected) < 0.1]
            if len(rows) != 2 or abs(sum(rows[0][1::2])-sum(rows[1][1::2])) > 0.02:
                raise ValueError("Ambiguous theory marker")
            return rows
        a, b, c, d = mark(ecs)[-1]
        _, f, _, h = mark(ccc)[0]
        yield dict(
            orbital=label,
            observed=value(y),
            lower=value(lo),
            upper=value(hi),
            pecs=value((b + d) / 2),
            ccc=value((f + h) / 2),
        )


def pecs_n2(svg, angles):
    """Digitize the red dashed 2s and 2p paths in the bottom row of Fig. 4."""
    paths = [
        e for e in ET.parse(svg).iter() if e.tag.endswith("path") and e.get("stroke")
    ]
    ticks = (536.644531, 549.527344, 562.4375, 575.320312, 588.230469)
    if any(str(v) not in paths[46].get("d") for v in ticks):
        raise ValueError("Unexpected logarithmic cross-section scale")
    for a in angles:
        row = dict(angle_deg=a)
        for label, index in (
            ("2s", 42),
            ("2p", 48),
            ("3s", 43),
            ("3p", 49),
            ("3d", 54),
        ):
            line = paths[index]
            pts = [
                tuple(map(float, p))
                for p in re.findall(r"[ML] ([\d.]+) ([\d.]+)", line.get("d"))
            ]
            x = pts[0][0] + (pts[-1][0] - pts[0][0]) * a / 180
            i = bisect_right([v[0] for v in pts], x)
            (left, lower), (right, upper) = pts[i - 1 : i + 1]
            y = lower + (upper - lower) * (x - left) / (right - left)

            def value(t):
                j = max(0, min(len(ticks) - 2, bisect_right(ticks, t) - 1))
                return 10 ** (
                    2 * j - 6 + 2 * (t - ticks[j]) / (ticks[j + 1] - ticks[j])
                )

            row[label] = value(y)
            half = float(line.get("stroke-width")) / 2
            row[label + "_line_low"] = value(y - half)
            row[label + "_line_high"] = value(y + half)
        yield row


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("figure", choices=("1", "4", "5"))
    p.add_argument("svg", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    if a.figure == "1":
        rows = [dict(zip(FIELDS, r, strict=True)) for r in observations(a.svg)]
    elif a.figure == "5":
        rows = list(total_observations(a.svg))
    else:
        rows = list(
            pecs_n2(
                a.svg, (5, 10, 15, 20, 25, 30, 35, 40, 60, 70, 80, 90, 100, 120, 140)
            )
        )
    with a.output.open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
