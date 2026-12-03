"""Directed fixed-point intervals for the elementary functions in the clock proof."""

from fractions import Fraction
from functools import lru_cache
from math import isqrt
from gravity.field_equations.hajduch import pi_bounds

SCALE = 1 << 78


class I:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        if lo > hi:
            raise ArithmeticError("Empty interval")
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        b = point(other)
        return I(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        b = point(other)
        return I(self.lo - b.hi, self.hi - b.lo)

    def __rsub__(self, other):
        return point(other) - self

    def __mul__(self, other):
        if type(other) is int:
            a, b = self.lo * other, self.hi * other
            return I(min(a, b), max(a, b))
        b = point(other)
        vals = (self.lo * b.lo, self.lo * b.hi, self.hi * b.lo, self.hi * b.hi)
        return I(min(vals) // SCALE, -(-max(vals) // SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if type(other) is int and other > 0:
            return I(self.lo // other, -(-self.hi // other))
        b = point(other)
        if b.lo <= 0 <= b.hi:
            raise ZeroDivisionError("Interval divisor contains zero")
        return self * I(SCALE * SCALE // b.hi, -(-SCALE * SCALE // b.lo))

    def __rtruediv__(self, other):
        return point(other) / self

    def square(self):
        low = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        return I(low // SCALE, -(-max(self.lo**2, self.hi**2) // SCALE))

    def sqrt(self):
        if self.lo < 0:
            raise ArithmeticError("Negative square-root argument")
        lo = isqrt(self.lo * SCALE)
        hi = isqrt(self.hi * SCALE)
        return I(lo, hi + int(hi * hi != self.hi * SCALE))

    def absmax(self):
        return Fraction(max(abs(self.lo), abs(self.hi)), SCALE)

    def strings(self, places=10):
        unit = 10**places
        lo = self.lo * unit // SCALE
        hi = -(-self.hi * unit // SCALE)

        def fmt(n):
            return (
                ("-" if n < 0 else "")
                + str(abs(n) // unit)
                + "."
                + str(abs(n) % unit).zfill(places)
            )

        return [fmt(lo), fmt(hi)]


@lru_cache(maxsize=256)
def number(v):
    q = Fraction(v) * SCALE
    return I(q.numerator // q.denominator, -(-q.numerator // q.denominator))


def point(v):
    if isinstance(v, I):
        return v
    if isinstance(v, float):
        raise TypeError("Supply rational data to the certificate")
    return number(v)


def box(a, b):
    return I(point(a).lo, point(b).hi)


def panels(a, b, n):
    a, b = point(a), point(b)
    edges = [a + (b - a) * j / n for j in range(n + 1)]
    return [box(l, r) for l, r in zip(edges, edges[1:])]


def atan(x):
    # atan is monotone. Each point expansion has a rigorous next-term bound.
    def endpoint(n):
        if n < 0:
            return -endpoint(-n)
        t = I(n, n)
        if 2 * n > SCALE:
            raise ValueError("Angle outside the small-argument chart")
        q = -t.square()
        power = total = t
        for j in range(1, 49):
            power = power * q
            inc = power / (2 * j + 1)
            if max(abs(inc.lo), abs(inc.hi)) <= 2:
                return total + I(min(0, inc.lo), max(0, inc.hi))
            total += inc
        raise ArithmeticError("Arctangent precision exhausted")

    return box(endpoint(x.lo), endpoint(x.hi))


PI = box(*pi_bounds(10**26))
SQRT3 = point(3).sqrt()


@lru_cache(maxsize=32768)
def point_geometry(n):
    s = I(n, n)
    r = (3 * s - 8).sqrt()
    t = s.sqrt() * r
    ratio = 16 * (s - 3) / ((t + SQRT3 * (4 - s)) * (4 - s + SQRT3 * t))
    return 3 * atan(ratio)


def angle(s):
    return box(point_geometry(s.lo), point_geometry(s.hi))
