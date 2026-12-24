"""Instantaneous variation of the measured separation speed of two moving spacecraft."""

from math import sqrt


def range_variation(first, second, first_change, second_change):
    def difference(pair1, pair2):
        return [b - a for a, b in zip(pair1, pair2, strict=True)]

    def dot(a, b):
        return sum(x * y for x, y in zip(a, b, strict=True))

    gap = difference(first[0], second[0])
    length = sqrt(dot(gap, gap))
    if length == 0:
        raise ValueError("The two endpoints must be separated")
    n = [x / length for x in gap]
    velocity = difference(first[1], second[1])
    radial = dot(n, velocity)
    dn = [(v - radial * u) / length for v, u in zip(velocity, n)]
    return dot(n, difference(first_change[1], second_change[1])) + dot(
        dn, difference(first_change[0], second_change[0])
    )
