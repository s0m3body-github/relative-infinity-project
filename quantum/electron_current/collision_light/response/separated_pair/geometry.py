"""Rotation and particle interchange for the probability of finding two electrons a distance d apart."""

from functools import cache
from math import pi, sqrt
from ...angular import cg


def direction_cosine(first, second, separation):
    if (
        min(first, second) <= 0
        or not abs(first - second) <= separation <= first + second
    ):
        raise ValueError("The three lengths must describe two nonzero radial positions")
    return 1 - (separation**2 - (first - second) ** 2) / (2 * first * second)


def exchange_average(forward, backward, overlap):
    density = (forward + backward) / 2
    return density + overlap, density - overlap


@cache
def body_coefficient(atom, projectile, total, m, swapped):
    # The radial vector of the second electron is along z. Only its magnetic index is zero.
    if swapped:
        return sqrt((2 * atom + 1) / (4 * pi)) * cg(atom, 0, projectile, m, total)
    return sqrt((2 * projectile + 1) / (4 * pi)) * cg(atom, m, projectile, 0, total)
