"""Sharp completion disk of a positive, unit-trace three-level state."""

from fractions import Fraction as F
from typing import NamedTuple
from quantum.electron_current.hajduch_electron_current import conj, mul, norm, scale


class Disk(NamedTuple):
    center: tuple
    radius2: F | None


def entry(z, i, j):
    return z[i, j] if i < j else conj(z[j, i])


def disk(p, z, pair):
    if len(p) != 3 or sum(p) != 1 or pair not in ((0, 1), (0, 2), (1, 2)):
        raise ValueError(
            "A unit-trace three-level preparation and ordered target pair are required"
        )
    i, k = pair
    j = 3 - i - k
    left, right = entry(z, i, j), entry(z, j, k)
    if p[j] == 0:
        valid = min(p) >= 0 and left == right == (0, 0)
        return Disk((0, 0), p[i] * p[k] if valid else None)
    center = scale(mul(left, right), F(1) / p[j])
    a, b = p[i] * p[j] - norm(left), p[k] * p[j] - norm(right)
    valid = min(*p, a, b) >= 0
    return Disk(center, a * b / p[j] ** 2 if valid else None)


def distance2(a, b):
    return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2


def central(rows):
    from statistics import mean
    from .records import PAIRS, STATES, components, folder

    for state in STATES:
        blocks = {
            route: components(
                {k: mean(v) for k, v in rows[folder(state, route)].items()}, route
            )
            for route in ("A", "B")
        }
        for source, target, pair in (("A", "B", (1, 2)), ("B", "A", (0, 1))):
            yield state, source, pair, disk(*blocks[source], pair), blocks[target][1][
                pair
            ]
        if len(state) == 1:
            block = components(
                {k: mean(v) for k, v in rows[folder(state, "plain")].items()}, "plain"
            )
            for pair in PAIRS:
                yield state, "plain", pair, disk(*block, pair), block[1][pair]
