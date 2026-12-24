"""Reproduce the vector contour vertices in Kramer et al. (2021), Figure 9."""

from functools import lru_cache
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

HERE = Path(__file__).parent
OUTPUT = HERE / "contours.json"
SOURCE = HERE.parents[2] / "build/double-parity/kramer.pdf"
SHA = "9d1b5b4dc304b1d6b1b11059a26d96ca97d1c0d43857523058f973c12bddc6a4"


# First local drawing coordinate points down. Second points to the right.
def axes(down, right):
    return [383.6 + (right - 133.2) / 480, (328.90909090909 - down) * 110 / 432]


def extract():
    if hashlib.sha256(SOURCE.read_bytes()).hexdigest() != SHA:
        raise ValueError("different source")
    page = subprocess.check_output(
        ["pdftocairo", "-svg", "-f", "26", "-l", "26", str(SOURCE), "-"]
    )
    paths = [
        v
        for v in ET.fromstring(page).iter()
        if v.tag.endswith("path") and "stroke" in v.attrib
    ]

    def points(s):
        return [list(map(float, p)) for p in re.findall(r"([0-9.]+) ([0-9.]+)", s)]

    box = points(paths[0].get("d"))
    if any(
        abs(x - y) > 0.1
        for p, q in zip(
            box,
            [[54, 133.2], [486, 133.2], [486, 565.2], [54, 565.2], [328.90909, 133.2]],
        )
        for x, y in zip(p, q)
    ):
        raise ValueError("plot calibration changed")
    lines = []
    for path in paths:
        if path.get("stroke") != "rgb(0%, 0%, 100%)":
            continue
        if path.get("stroke-width") != "1.44":
            raise ValueError("stroke")
        for chain in path.get("d").split("M ")[1:]:
            p = points(chain)
            if lines and p[0] == lines[-1][-1]:
                lines[-1].extend(p[1:])
            else:
                lines.append(p)
    if len(lines) != 3:
        raise ValueError("three contours required")
    loops = []
    for p in lines:
        if max(abs(x - y) for x, y in zip(p[0], p[-1])) > 0.02:
            raise ValueError("open contour")
        loops.append([axes(*point) for point in p[:-1]])
    loops.sort(key=lambda z: max(x for x, y in z))
    x, y = axes(*[sum(z) / 4 for z in zip(*points(paths[-1].get("d")))])
    if abs(x - 383.997) > 0.001 or abs(y - 12.60889) > 0.1:
        raise ValueError("cross-check")
    return dict(paper=SHA, levels=[68.3, 95.4, 99.7], cross=[x, y], curves=loops)


@lru_cache(maxsize=1)
def read():
    data = json.loads(OUTPUT.read_bytes())
    if data["paper"] != SHA:
        raise ValueError("source digest")
    return data["curves"]


def interval(theta, level=1):
    loop = read()[level]
    hits = sorted(
        x + (theta - y) * (u - x) / (v - y)
        for (x, y), (u, v) in zip(loop, loop[1:] + loop[:1])
        if min(y, v) <= theta < max(y, v)
    )
    if not hits:
        return None
    if len(hits) != 2:
        raise ValueError("disconnected contour")
    return hits


if __name__ == "__main__":
    OUTPUT.write_text(json.dumps(extract(), separators=(",", ":")) + "\n")
    for h in (0, 12.60889, 13):
        print(h, [interval(h, l) for l in range(3)])
