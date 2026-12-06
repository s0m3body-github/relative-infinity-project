"""Outward integer intervals and Taylor steps with a bounded fourth coefficient."""

from fractions import Fraction as F
from math import ceil, floor, isqrt

from gravity.static_fields.finite_gravity import rational


class I:
    """Closed intervals on a 96-bit dyadic grid."""

    __slots__ = ("a", "b")
    unit = 1 << 96

    def __init__(self, low, high=None):
        low = rational(low)
        high = low if high is None else rational(high)
        if low > high:
            raise ValueError("Reversed interval.")
        self.a, self.b = floor(low * self.unit), ceil(high * self.unit)

    @classmethod
    def raw(cls, a, b):
        result = cls.__new__(cls)
        result.a, result.b = a, b
        return result

    @property
    def low(self):
        return F(self.a, self.unit)

    @property
    def high(self):
        return F(self.b, self.unit)

    def contains(self, value):
        return self.low <= value <= self.high

    def overlaps(self, other):
        return max(self.a, other.a) <= min(self.b, other.b)

    def hull(self, other):
        return I.raw(min(self.a, other.a), max(self.b, other.b))

    def padded(self):
        pad = (self.b - self.a) // 4 + 8
        return I.raw(self.a - pad, self.b + pad)

    def __neg__(self):
        return I.raw(-self.b, -self.a)

    def __add__(self, other):
        if isinstance(other, int):
            return I.raw(self.a + other * self.unit, self.b + other * self.unit)
        if isinstance(other, F):
            other = I(other)
        if not isinstance(other, I):
            return NotImplemented
        return I.raw(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, int):
            a, b = self.a * other, self.b * other
            return I.raw(min(a, b), max(a, b))
        if isinstance(other, F):
            other = I(other)
        if not isinstance(other, I):
            return NotImplemented
        products = (
            self.a * other.a,
            self.a * other.b,
            self.b * other.a,
            self.b * other.b,
        )
        return I.raw(min(products) // self.unit, -(-max(products) // self.unit))

    __rmul__ = __mul__

    def reciprocal(self):
        if self.a <= 0 <= self.b:
            raise ZeroDivisionError("An interval divisor contains zero.")
        squared = self.unit * self.unit
        return I.raw(squared // self.b, -(-squared // self.a))

    def __truediv__(self, other):
        if isinstance(other, int) and other > 0:
            return I.raw(self.a // other, -(-self.b // other))
        if isinstance(other, (int, F)):
            other = I(other)
        if not isinstance(other, I):
            return NotImplemented
        return self * other.reciprocal()

    def __rtruediv__(self, other):
        return self.reciprocal() * other

    def sqrt(self):
        if self.a < 0:
            raise ValueError("Square root outside its real domain.")
        b = isqrt(self.b * self.unit)
        return I.raw(isqrt(self.a * self.unit), b + int(b * b < self.b * self.unit))


ZERO = I(0)
ONE = I(1)


class Taylor:
    """Taylor coefficients divided by factorial, with interval-valued entries."""

    __slots__ = ("c",)

    def __init__(self, coeff):
        self.c = coeff

    def __neg__(self):
        return Taylor([-x for x in self.c])

    def __add__(self, other):
        if isinstance(other, Taylor):
            return Taylor([a + b for a, b in zip(self.c, other.c, strict=True)])
        return Taylor([self.c[0] + other, *self.c[1:]])

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, Taylor):
            return Taylor([a * other for a in self.c])
        return Taylor(
            [
                sum((self.c[j] * other.c[k - j] for j in range(k + 1)), ZERO)
                for k in range(len(self.c))
            ]
        )

    __rmul__ = __mul__

    def reciprocal(self):
        first = self.c[0].reciprocal()
        out = [first]
        for k in range(1, len(self.c)):
            out.append(
                -first * sum((self.c[j] * out[k - j] for j in range(1, k + 1)), ZERO)
            )
        return Taylor(out)

    def __truediv__(self, other):
        if isinstance(other, Taylor):
            return self * other.reciprocal()
        return Taylor([a / other for a in self.c])

    def __rtruediv__(self, other):
        return self.reciprocal() * other

    def sqrt(self):
        out = [self.c[0].sqrt()]
        for k in range(1, len(self.c)):
            known = sum((out[j] * out[k - j] for j in range(1, k)), ZERO)
            out.append((self.c[k] - known) / (2 * out[0]))
        return Taylor(out)


def _coefficients(rhs, state, order):
    columns = [[x] for x in state]
    for k in range(order):
        rates = rhs(*(Taylor(v) for v in columns))
        for coeff, rate in zip(columns, rates, strict=True):
            if isinstance(rate, Taylor):
                value = rate.c[k]
            elif k == 0:
                value = rate if isinstance(rate, I) else I(rate)
            else:
                value = ZERO
            coeff.append(value / (k + 1))
    return columns


def advance(rhs, initial, length, cells):
    """Prove a tube for each step, then enclose its integral by Taylor's theorem."""
    if not isinstance(cells, int) or cells < 1 or length < 0:
        raise ValueError("Use positive cell count and nonnegative path length.")
    if length == 0:
        return initial
    h = I(rational(length) / cells)
    span = I.raw(0, h.b)
    state = initial
    for _ in range(cells):
        tube = state
        for _attempt in range(12):
            rates = rhs(*tube)
            trial = tuple(x + span * f for x, f in zip(state, rates, strict=True))
            if all(a.a <= b.a and b.b <= a.b for a, b in zip(tube, trial, strict=True)):
                break
            tube = tuple(a.hull(b).padded() for a, b in zip(tube, trial, strict=True))
        else:
            raise ArithmeticError("The Picard tube did not close at this spacing.")
        start = _coefficients(rhs, state, 3)
        remainder = _coefficients(rhs, tube, 4)
        end = []
        for c, bounds in zip(start, remainder, strict=True):
            value = bounds[4]
            for entry in reversed(c):
                value = entry + h * value
            end.append(value)
        state = tuple(end)
    return state
