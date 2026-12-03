"""One signed-angle star layer and the radial traction on a common cut."""

from dataclasses import dataclass
from math import asin, asinh, atan2, pi, sqrt


def deficit(s):
    if s <= 8 / 3:
        raise ValueError("The four-simplex must have Lorentzian volume")
    # delta = 3 [acos(-1/2)-acos(z)] with z=(s-4)/(2s-4).
    # Subtract the endpoint angle by its sine/cosine, retaining the signed turn.
    t = sqrt(s * (3 * s - 8))
    return 3 * atan2(sqrt(3) * (s - 4) + t, -(s - 4) + sqrt(3) * t)


def kernel(s):
    return 12 / ((s - 2) * sqrt(3 * s - 8))


def density(s, lam):
    return 2 * sqrt(s) * deficit(s) - 2 * lam * sqrt(3 * s - 8) / 3


def response(s, lam):
    return deficit(s) / sqrt(s) - lam / sqrt(3 * s - 8)


def rates(s, lam):
    root = sqrt(3 * s - 8)
    j = deficit(s) / sqrt(s)
    k = kernel(s)
    h = j - lam / root
    hp = (k - j) / (2 * s) + 1.5 * lam / root**3
    return h, hp, k


def cut_derivative(x, v, lam):
    h, hp, k = rates(x + v * v, lam)
    return k - h - 2 * v * v * hp


@dataclass(frozen=True)
class Layer:
    length: float
    start: float
    end: float
    s: float

    @property
    def volume(self):
        return 2 * self.length * sqrt(3 * self.s - 8) / 3

    def h(self, lam):
        return response(self.s, lam)

    def lapse_force(self, lam, mu):
        return (
            density(self.s, lam) - 2 * self.start * self.end * self.h(lam) - 8 * pi * mu
        )


def layer(left, right, length):
    if length <= 0:
        raise ValueError("Timelike segment needs positive proper duration")
    start = (left - right) / (2 * length) - length / 2
    return Layer(length, start, start + length, left + start * start)


def bend(x, v, w):
    if v == w:
        return 0.0
    pv, pw = sqrt(3 * (x + v * v) - 8), sqrt(3 * (x + w * w) - 8)
    if v * w > 0:
        diff = (w - v) * (w + v) / (w * pv + v * pw)
    elif x > 8 / 3:
        diff = (w * pv - v * pw) / (3 * x - 8)
    else:
        raise ValueError("The junction crosses a degenerate normal plane")
    scaled = diff / sqrt((x + v * v - 2) * (x + w * w - 2))
    if x == 2:
        return 12 * scaled
    weight = sqrt(2 * abs(x - 2))
    angle = asinh(weight * scaled) if x > 2 else asin(weight * scaled)
    return 12 * angle / weight


def junction(left, right, x, lam):
    return (
        -left.start * left.h(lam)
        + right.end * right.h(lam)
        - bend(x, left.end, right.start)
    )


def balances(lengths, radii, lam, mu):
    segments = [layer(x, y, h) for x, y, h in zip(radii, radii[1:], lengths)]
    return (
        [e.lapse_force(lam, mu) for e in segments],
        [
            junction(left, right, x, lam)
            for left, right, x in zip(segments, segments[1:], radii[1:])
        ],
    )
