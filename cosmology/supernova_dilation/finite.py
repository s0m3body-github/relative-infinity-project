"""Finite transport on a radial path and a rational check against the released widths."""

import argparse
import csv
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def light_arrival(stages, emitted, distance):
    """Advance an event by a fixed comoving path using local cycles and exact rationals.

    Each stage is (number of cycles, comoving distance per cycle). The counter
    labels are an ordering for the homogeneous history. Only differences enter.
    """
    emitted, distance = Q(emitted), Q(distance)
    if min(emitted, distance) < 0:
        raise ValueError("negative emission phase or path length")
    position = Q(0)
    for duration, rate in stages:
        duration, rate = Q(duration), Q(rate)
        if min(duration, rate) <= 0:
            raise ValueError("each stage needs positive duration and light advance")
        end = position + duration
        begin = max(position, emitted)
        if end >= begin:
            available = (end - begin) * rate
            if distance <= available:
                return begin + distance / rate
            distance -= available
        position = end
    raise ValueError("history ends before reception")


def check_reference(out):
    groups = defaultdict(list)
    with (ROOT / "inputs/widths.csv").open() as f:
        for row in csv.DictReader(f):
            z, width, error = (Q(row[name]) for name in ("z", "width", "error"))
            if 0 < error < width:
                groups[row["cid"]].append((z, width, error))
    ticks = 10**8
    lower = upper = 0
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "cid",
                "stretch_num",
                "stretch_den",
                "chi2_lower_ticks",
                "chi2_upper_ticks",
            ]
        )
        for cid, rows in sorted(groups.items(), key=lambda item: int(item[0])):
            stretch = 1 + rows[0][0]
            assert all(1 + z == stretch for z, _, _ in rows)
            # Identity check only. The catalogue fixes the ratio here; these
            # bookkeeping stages are not inferred cosmological histories.
            stages = [(2, stretch), (5, Q(1)), (4, stretch)]
            split = [(2, stretch), (2, Q(1)), (3, Q(1)), (4, stretch)]
            path = 2 * stretch + 1
            period = Q(1, 2)
            r0 = light_arrival(stages, 0, path)
            r1 = light_arrival(stages, period, path)
            assert r1 - r0 == stretch * period
            assert light_arrival(split, period, path) == r1
            delta = sum((obs - stretch for _, obs, _ in rows), Q(0))
            chi = delta**2 / sum((err**2 for _, _, err in rows), Q(0))
            scaled = ticks * chi
            lo = scaled.numerator // scaled.denominator
            hi = -(-scaled.numerator // scaled.denominator)
            lower += lo
            upper += hi
            w.writerow([cid, stretch.numerator, stretch.denominator, lo, hi])
    print(
        f"{len(groups)} events; fixed b=1 chi-square between {lower}/{ticks} and {upper}/{ticks}"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    check_reference(parser.parse_args().out)
