"""A four-intersection update integrated from the smooth spherical vacuum balances."""

from fractions import Fraction as F
from functools import cache
from itertools import pairwise

from foundations.finite_math.relative_infinity_toolkit_v02 import log_interval
from gravity.static_fields.finite_gravity import rational

from .clouds import MIRROR, STATION
from .interval import I


@cache
def _potential(mass, r):
    # The constant inside the logarithm cancels around any four intersections.
    log = log_interval(2 * (r - mass), F(1, 10**24))
    return r + mass * I(log["low"], log["high"])


def fourth_radius(mass, past, along_in, along_out):
    """Enclose the fourth radius given three ordered corners in an untrapped cell."""
    mass = rational(mass)
    past, inside, outside = (
        x if isinstance(x, I) else I(x) for x in (past, along_in, along_out)
    )
    if mass < 0 or min(inside.low, past.low, outside.low) <= mass:
        raise ValueError("Require untrapped initial radii and nonnegative mass.")
    if inside.low > past.high or past.low > outside.high:
        raise ValueError("Require inward and outward boundary rays in that order.")
    if mass == 0:
        return inside + outside - past

    def potential(r):
        return I(_potential(mass, r.low).low, _potential(mass, r.high).high)

    target = potential(inside) + potential(outside) - potential(past)
    # The ordered true fourth radius lies between the inward and outward corners.
    box = I(inside.low, outside.high)
    for _ in range(12):
        mid = (box.low + box.high) / 2
        # 1/Phi'(r) = 1-mass/r. The mean-value theorem bounds the inverse.
        correction = (target - _potential(mass, mid)) * (1 - mass / box)
        new = I(
            max(box.low, mid + correction.low), min(box.high, mid + correction.high)
        )
        if (new.a, new.b) == (box.a, box.b):
            break
        box = new
    return box


def grid(mass, subdivisions):
    """Advance from two intersecting boundary rays with linearly spaced areal radii."""
    if not isinstance(subdivisions, int) or subdivisions < 1:
        raise ValueError("Use a positive number of divisions on each boundary ray.")
    center = (MIRROR + STATION) / 2
    spacing = (STATION - center) / subdivisions
    row = [I(center + j * spacing) for j in range(subdivisions + 1)]
    for i in range(1, subdivisions + 1):
        next_row = [I(center - i * spacing)]
        for past, along_out in pairwise(row):
            next_row.append(fourth_radius(mass, past, next_row[-1], along_out))
        row = next_row
    return row[-1]
