"""Exact observable distances for the archived finite set of cosmological forecasts."""

import gzip
import json
from fractions import Fraction
from itertools import combinations
from math import isqrt
from pathlib import Path

from ....distances import squared_residual


def period_bounds():
    with gzip.open(Path(__file__).with_name("forecasts.json.gz"), "rt") as stream:
        data = json.load(stream, parse_float=Fraction)
    results = {}
    for detector, cov_name in (("act", "measurement_cov"), ("desi", "conditional_cov")):
        cov = data["observations"][detector][cov_name]
        # Roundoff in a computed Schur complement can spoil exact symmetry.
        cov = [
            [(a + b) / 2 for a, b in zip(row, col, strict=True)]
            for row, col in zip(cov, zip(*cov), strict=True)
        ]
        for label in ("high", "red"):
            for coupling in (1, 16):
                pairs = {}
                for i, j in combinations((31, 30, 29), 2):
                    a, b = (
                        data["models"][f"{label}/1e-{p}-d{coupling}"][detector]
                        for p in (i, j)
                    )
                    if detector == "desi":
                        a, b = a["predicted"], b["predicted"]
                    z = squared_residual(
                        [x - y for x, y in zip(a, b, strict=True)], cov
                    )
                    scale = 10**6
                    floor = isqrt(z.numerator * scale**2 // z.denominator)
                    lo = Fraction(floor, scale)
                    hi = lo if lo**2 == z else Fraction(floor + 1, scale)
                    pairs[i, j] = (lo, hi)
                results[label, coupling, detector] = pairs
    return results


if __name__ == "__main__":
    for key, pairs in period_bounds().items():
        print(*key, [(pair, float(lo), float(hi)) for pair, (lo, hi) in pairs.items()])
