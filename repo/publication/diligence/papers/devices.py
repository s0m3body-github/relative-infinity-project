"""Recheck every differing station for the permanent labels, with physical-time trajectories."""

from itertools import combinations
from functools import lru_cache
import json
import numpy as np
from . import mechanics as m

CUTS = [172, 173, 174, 177, 178]
SIZES = [5.0, 4.8, 4.5, 4.5, 4.9]


def survey(steps):
    catalogue = m.catalogue(1024)
    gains, h, e, _ = m.parameters(1024)
    banks = np.tile(h, (32, 1))
    for label, bank in enumerate(banks):
        for j, (k, size) in enumerate(zip(CUTS, SIZES)):
            bank[k - 1] += size * 1e-6 * (1 if label & (1 << j) else -1)

    @lru_cache(None)
    def read(g, s):
        return float(m.path(g, s, steps, 12)[0][-1])

    def distance(k, left, right):
        x, y = gains[k - 1] + e, gains[k] - e
        return max(abs(read(a, x) - read(b, y)) for a, b in zip(left, right))

    first, minimum, all_gaps = [], [], []
    for left, right in combinations(banks, 2):
        gaps = []
        for k in CUTS:
            if left[k - 1] != right[k - 1]:
                a, b = (left, right) if left[k - 1] < right[k - 1] else (right, left)
                gaps.append(distance(k, a, b))
        first.append(gaps[0])
        minimum.append(min(gaps))
        all_gaps.extend(gaps)
    low, high = h.copy(), h.copy()
    low[173] -= 5e-6
    high[173] += 3e-6
    answers = []
    for f in catalogue[172:175]:
        answers.append(
            "".join(
                str(int(m.inside(n * 36000000 * f.numerator, f.denominator, 1041074)))
                for n in (1262, 1280)
            )
        )
    return dict(
        pairs=len(first),
        first_max=max(first),
        different_cuts=len(all_gaps),
        covered=sum(x < 0.2 for x in minimum),
        maximum=max(all_gaps),
        winning_cuts=sum(x < 0.2 for x in all_gaps),
        survey4=distance(174, low, high),
        answers=answers,
    )


if __name__ == "__main__":
    print(json.dumps({s: survey(s) for s in (128, 256)}, indent=2))
