"""Read numerical drawing primitives of the authors' Fig3.eps without executing it."""

import argparse
import hashlib
import re
from fractions import Fraction as F
from pathlib import Path

from quantum.electron_current.field_analysis import decimal, write

HASH = "2d99ac3700a16b80cc059b71ff48a2468031610ff51ad6d5bc61d2f8df2bb794"


def extract(source, output):
    raw = source.read_bytes()
    if hashlib.sha256(raw).hexdigest() != HASH:
        raise ValueError("Expected Fig3.eps from arXiv:1205.4235v2")
    drawing = raw.decode("latin-1")
    # Major ticks are days since MJD 55199 and fractional ratio in 1e-15.
    for x in (851, 1275, 1698, 2121, 2545):
        assert f"{x} 2020 m\n{x} 1977 l" in drawing
    for y in (1793, 1549, 1304, 1059, 815, 570, 325):
        assert f"568 {y} m\n611 {y} l" in drawing
    marker = r"^(\d+) (\d+) 20 20 rectfill$"
    centers = [(int(x) + 10, int(y) + 10) for x, y in re.findall(marker, drawing, re.M)]
    assert len(centers) == len(dict(centers)) == 24
    caps = {}
    for x1, y1, x2, y2 in re.findall(r"^(\d+) (\d+) m\n(\d+) (\d+) l$", drawing, re.M):
        x1, y1, x2, y2 = map(int, (x1, y1, x2, y2))
        if y1 == y2 and x2 - x1 == 34:
            caps.setdefault(x1 + 17, []).append(y1)
    rows = []
    for x, y in centers:
        low, high = sorted(caps[x])
        assert low < y < high and abs(high + low - 2 * y) <= 2
        day = F(4000 * (x - 2545), 2545 - 851)
        ratio = F(8 * (1304 - y), 1304 - 325)
        sigma = F(4 * (high - low), 1304 - 325)
        rows.append([decimal(day, 3), decimal(ratio, 6), decimal(sigma, 6)])
    output.mkdir(parents=True, exist_ok=True)
    write(output, "fountain_points", "days_from_perihelion ratio_e15 sigma_e15", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("eps", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    extract(args.eps, args.output)
