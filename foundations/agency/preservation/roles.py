"""Allow all private mixtures of the same sign encoder, or supply two roles."""
from fractions import Fraction as F

from .line import HALF, levels, joint, match, mean, observations, payoff
from ..diagnosis.cell import compile_clock, read


def symmetric(points):
    best = (HALF, 0, F(0))
    for k, ((a, b), (u, v)) in enumerate(zip(points, points[1:])):
        x, y = u-a, v-b
        curve = y*y-x*x
        probes = [F(0), F(1)]
        if curve:
            t = (x*a-y*b)/curve
            if 0 < t < 1:
                probes.append(t)
        for t in probes:
            p = a+t*x, b+t*y
            best = max(best, (payoff(p, p), k, t))
    return best


def clocks(raw, threshold):
    ratios = {w: y/x for w, (x, y) in raw.items()}
    select = set(sorted(set(ratios.values()))[:threshold])
    mapping = {word: int(v in select) for word, v in ratios.items()}
    table, widths = compile_clock(mapping)
    if any(read(table, w) != v for w, v in mapping.items()):
        raise ArithmeticError("clock")
    observed = mean(raw, lambda w: (-1)**read(table, w))
    return observed, dict(occupied=widths, table=table)


def assess(world):
    raw = observations(world)
    points = list(levels(raw))
    best, i, j = max((payoff(f, g), i, j) for i, f in enumerate(points)
                     for j, g in enumerate(points))
    equal, at, randomize = symmetric(points)
    identical = max(payoff(p, p) for p in points)
    first, a = clocks(raw, i)
    later, b = clocks(raw, j)
    flags = []
    if (first, later) != (points[i], points[j]) or not best >= equal >= identical:
        flags.append("bounds")
    base = joint(first, later, F(1))
    other = joint(later, first, F(1))
    if base != other or match(base) != best or match(joint(first, later, 0)) != HALF:
        flags.append("role")
    # An uncalibrated shared coin assigns identical encoders on both sides.
    locked = max(match(joint(p, p, 1)) for p in points)
    if locked != identical:
        flags.append("common program")
    gain = max(abs(y-x) for x, y in points)
    honest = [p for p in points if abs(p[1]-p[0]) == gain]
    both = max(payoff(f, g) for f in honest for g in honest)
    either = max(payoff(f, g) for f in honest for g in points)
    if not both <= either <= best:
        flags.append("direct")
    return dict(flags=flags, joint=best, symmetric=equal, edge=at, mix=randomize,
                identical_thresholds=identical, both_individual=both, one_individual=either,
                cuts=[i, j], means=[first, later], circuits=[a, b])
