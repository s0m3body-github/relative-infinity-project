"""Compute the light intersections from completed exchanges and local clock counts."""

from bisect import bisect_left, bisect_right
from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache
from itertools import pairwise
from math import ceil, floor

from gravity.spherical_collapse.collapse import TICKS
from gravity.spherical_collapse.exterior.clouds import MIRROR, STATION
from gravity.spherical_collapse.exterior.interval import I

from .contacts import area_radius, edge_histogram, vacuum_loads

PAST = (MIRROR + STATION) / 2
INNER = F(7, 5)


@dataclass(frozen=True)
class Record:
    crossing: I
    echo: I


def rate(label):
    return (1 - 1 / label).sqrt() if isinstance(label, I) else I(1 - 1 / label).sqrt()


def _branch(weights):
    fixed, single, double = weights
    # d(r f)/dr >= 1, d(r/f)/dr is increasing, with f=sqrt(1-1/r).
    f0 = rate(INNER)
    slope = fixed + single + double * (1 - 3 / (2 * INNER)) / (f0 * f0 * f0)
    if slope.low <= 0:
        raise ValueError(
            "This ring has no certified increasing branch here. Two gated ends have minimum radius 3√3/2."
        )
    return slope.low


def _indices(table, target):
    lo = bisect_right(table, target.a, key=lambda item: item.b) - 1
    hi = bisect_left(table, target.b, key=lambda item: item.a)
    if lo < 0 or hi >= len(table):
        raise ValueError("The record lies outside the prepared annulus.")
    return lo, hi


def finite_record(cycle, per_unit, slots=None):
    """Bracket the order reversal on adjacent shells. Optional finite probe register."""
    if not isinstance(per_unit, int) or per_unit < 20 or per_unit % 20:
        raise ValueError("Use a positive multiple of 20 shells per radius unit.")
    if slots is not None and (not isinstance(slots, int) or slots < 1):
        raise ValueError("Use a positive slot count.")
    h = F(1, per_unit)
    weights = edge_histogram(cycle)
    _branch(weights)
    first = floor(INNER * per_unit)
    outer = F(17, 10)
    if area_radius(outer, rate(outer), weights).low <= STATION:
        outer = F(5, 2)
    last = ceil(outer * per_unit)
    rates, areas, times = [], [], []
    for j, busy in enumerate(vacuum_loads(first, last, per_unit), first):
        available = 1 - busy
        if slots is not None:
            available = F(round(slots * available), slots)
        if available <= 0:
            raise ValueError("A closed face blocks the selected ray.")
        f = I(available).sqrt()
        elapsed = times[-1] + h / (rates[-1] * f) if rates else I(0)
        areas.append(area_radius(j * h, f, weights))
        rates.append(f)
        times.append(elapsed)
    if any(b.a <= a.b for a, b in pairwise(areas)):
        raise ValueError("The area readings fail to resolve consecutive shells.")

    def station(r):
        if weights[1] == 1:
            index = int(r * per_unit) - first
            return index, index
        return _indices(areas, I(r))

    def readings(values, indices):
        i, j = indices
        return I(values[i].low, values[j].high)

    inside, past, outside = [station(r) for r in (MIRROR, PAST, STATION)]
    ci, cp, co = [readings(times, idx) for idx in (inside, past, outside)]
    # Equality of arrival from I and from O occurs where C_j = C_I+C_O-C_P.
    cross = _indices(times, ci + co - cp)
    echo = 2 * TICKS * readings(rates, outside) * (co - ci)
    return Record(readings(areas, cross), echo)


def _invert(target, low, high, function, min_slope):
    """Enclose the unique inverse of an increasing continuous readout."""
    if function(low).high > target.low or function(high).low < target.high:
        raise ValueError("The readout is outside the inversion bracket.")
    for _ in range(72):
        mid = (low + high) / 2
        val = function(mid)
        if val.high < target.low:
            low = mid
        elif val.low > target.high:
            high = mid
        else:
            return I(
                max(low, mid + (target.low - val.high) / min_slope),
                min(high, mid + (target.high - val.low) / min_slope),
            )
    return I(low, high)


@cache
def integrated(label, cells):
    """Composite Simpson enclosure of the derived reciprocal transfer speed."""
    if not isinstance(cells, int) or cells < 2 or cells % 2 or label < INNER:
        raise ValueError("Use an even cell count and the certified exterior annulus.")
    h = (label - INNER) / cells
    total = I(0)
    for i in range(cells + 1):
        r = INNER + i * h
        weight = 1 if i in (0, cells) else 4 if i % 2 else 2
        total += I(weight * r / (r - 1))
    upper = total * h / 3
    error = (label - INNER) * h**4 * 24 / (180 * (INNER - 1) ** 5)
    return I(upper.low - error, upper.high)


def limiting_record(cycle, cells):
    weights = edge_histogram(cycle)
    slope = _branch(weights)

    def area(r):
        return area_radius(r, rate(r), weights)

    def label(r):
        if weights[1] == 1:
            return I(r)
        return _invert(I(r), INNER, F(5, 2), area, slope)

    inside, past, outside = [label(r) for r in (MIRROR, PAST, STATION)]

    def elapsed(box):
        return I(integrated(box.low, cells).low, integrated(box.high, cells).high)

    ci, cp, co = [elapsed(r) for r in (inside, past, outside)]
    cross = _invert(
        ci + co - cp, inside.low, outside.high, lambda r: integrated(r, cells), F(1)
    )
    return Record(area(cross), 2 * TICKS * rate(outside) * (co - ci))
