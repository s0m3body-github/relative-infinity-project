"""Test population ordering after the final swaps, including fixed detector offsets."""

from fractions import Fraction as F
from itertools import combinations
from statistics import mean, variance

from gravity.static_fields.compare_static_gravity import root_bounds
from .records import STATES, calibrated, folder

# In the authors' final frame the expectations are p1-p0, p2-p1,
# p0-p2, p0-p2. Keep BOTH measurements of the redundant edge.
EDGES = (("A", "0011"), ("B", "1122"), ("A", "1122"), ("B", "0011"))


def tail4(delta, se2):
    """Outward upper bound of a one-sided t(4) tail with squared SE se2."""
    if se2 <= 0:
        raise ValueError("Positive repeat variance required")
    lo, hi = root_bounds(delta**2 / (4 * se2 + delta**2), 10**12)
    u = lo if delta >= 0 else -hi
    return (1 - u) ** 2 * (2 + u) / 4


def order_tests(rows, differences):
    cases = (
        list(combinations(STATES, 2)) if differences else [(None, s) for s in STATES]
    )
    for first, last in cases:
        means, variances = [], []
        strict_ranges = []
        for route, key in EDGES:
            y = rows[folder(last, route)][key]
            x = rows[folder(first, route)][key] if first else (F(0),)
            if len(y) != 5 or (first and len(x) != 5):
                raise ValueError("t(4) calibration requires five repeats")
            means.append(mean(y) - mean(x))
            variances.append(variance(y) / 5 + (variance(x) / 5 if first else 0))
            strict_ranges.append((min(y) - max(x), max(y) - min(x)))
        # Against an impossible common ordering, all four signs must agree.
        # Either sign could have been selected. Include every prepared input or pair.
        for sign in (-1, 1):
            p = max(tail4(sign * d, v) for d, v in zip(means, variances))
            ordered = all(lo > 0 if sign > 0 else hi < 0 for lo, hi in strict_ranges)
            yield first, last, sign, tuple(means), p, min(
                F(1), 2 * len(cases) * p
            ), ordered


if __name__ == "__main__":
    for differences in (False, True):
        best = min(order_tests(calibrated(), differences), key=lambda r: r[4])
        first, last, sign, means, p, adjusted, ordered = best
        print(
            first,
            last,
            sign,
            [round(float(m), 5) for m in means],
            float(p),
            float(adjusted),
            ordered,
        )
