"""Outward bounds on the omitted peak force while the metrology varies jointly."""

import csv
from dataclasses import dataclass, replace
from fractions import Fraction as F
from functools import lru_cache

from gravity.static_fields.compare_static_gravity import root_bounds
from .model import (
    DATA,
    ROOT_SCALE,
    amplitude,
    centre,
    kernel,
    nominal,
    support_radius,
    tail_factor,
)
from .moments import ShapeMoments, rounded


@dataclass(frozen=True)
class Band:
    lo: F
    hi: F

    def __add__(self, value):
        if isinstance(value, Band):
            return Band(self.lo + value.lo, self.hi + value.hi)
        return Band(self.lo + value, self.hi + value)

    __radd__ = __add__

    def __neg__(self):
        return Band(-self.hi, -self.lo)

    def __mul__(self, value):
        if isinstance(value, Band):
            values = [a * b for a in (self.lo, self.hi) for b in (value.lo, value.hi)]
        else:
            values = [self.lo * value, self.hi * value]
        return Band(*rounded((min(values), max(values)), 10**42))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if other.lo <= 0:
            raise ValueError("The normalization needs a positive lower bound")
        return self * Band(1 / other.hi, 1 / other.lo)

    def square(self):
        return Band(
            0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2),
            max(self.lo**2, self.hi**2),
        )


def survey_limits():
    s = nominal()
    with (DATA / "survey.csv").open(newline="") as stream:
        spreads = {r["quantity"]: F(r["quoted_spread"]) for r in csv.DictReader(stream)}
    return tuple(
        replace(s, **{k: getattr(s, k) + sign * v for k, v in spreads.items()})
        for sign in (-1, 1)
    )


def distance_box(lo, hi):
    if not (0 < lo.azimuth_deg <= hi.azimuth_deg < 90 and 0 <= lo.z <= hi.z):
        raise ValueError("This Hanford box uses first-quadrant monotonicity")
    # Factor out rho exactly. Repeated independent Cartesian occurrences of
    # the same survey distance would unnecessarily widen the enclosure.
    corners = [centre(F(1), angle, 0) for angle in (lo.azimuth_deg, hi.azimuth_deg)]
    z = Band(lo.z / hi.rho, hi.z / lo.rho)
    d = tuple(
        Band(
            min(v[i] - err for v, err in corners), max(v[i] + err for v, err in corners)
        )
        for i in (0, 1)
    ) + (z,)
    square = 1 + z.square()
    return d, square


def norm(v):
    a, b = v
    return Band(*amplitude((a.lo, a.hi), (b.lo, b.hi)))


def normalized_terms(h, lo, hi, order, power):
    d, square = distance_box(lo, hi)
    r0, r1 = [(s.pair_radius if h == 2 else s.triple_radius) for s in (lo, hi)]
    shapes = ShapeMoments(lo, hi)
    zero = Band(F(0), F(0))
    pieces = []
    for n, terms in enumerate(kernel(d, order, square, power)):
        real = imag = zero
        if n >= h and (n - h) % 2 == 0:
            for (i, j, k), coefficient in terms.items():
                if k % 2:
                    continue
                a, b = shapes.angular(i, j, k, r0, h, r1)
                real += coefficient * Band(*a)
                imag += coefficient * Band(*b)
        radial = Band(1 / hi.rho**n, 1 / lo.rho**n)
        pieces.append((real * radial, imag * radial))

    return pieces


def subtotal(seq):
    return tuple(sum((p[j] for p in seq), Band(F(0), F(0))) for j in (0, 1))


@lru_cache(maxsize=32)
def box_errors(h, lo, hi, order=14):
    _, square = distance_box(lo, hi)
    normalized_r = root_bounds(square.lo, ROOT_SCALE)[0]
    rlo = lo.rho * normalized_r
    support = support_radius(hi.pair_radius if h == 2 else hi.triple_radius, hi)
    if support >= rlo:
        raise ValueError("Overlapping source and mirror expansion regions")
    prefactor = 2 * h * hi.G * hi.slug_mass * hi.mirror_mass * 10**12
    tail = prefactor / rlo**2 * tail_factor(support / rlo, order)
    pieces = normalized_terms(h, lo, hi, order, 2)

    out = {}
    for degree in (h, h + 2):
        a = subtotal(pieces[: degree + 1])
        b = subtotal(pieces[degree + 1 :])
        denom = norm(a) + norm(tuple(x + y for x, y in zip(a, b, strict=True)))
        # Compare amplitudes without subtracting two separately uncertain large forces.
        numerator = 2 * (a[0] * b[0] + a[1] * b[1]) + b[0].square() + b[1].square()
        projected = (
            max(abs(numerator.lo), abs(numerator.hi)) / denom.lo
            if denom.lo > 0
            else norm(b).hi
        )
        error = (
            min(projected, norm(b).hi) * prefactor / (lo.rho**2 * normalized_r**3)
            + tail
        )
        out[degree] = rounded((0, error), 10**12)[1]
    return out


@lru_cache(maxsize=2)
def survey_errors(h):
    """Cover the full Table I rectangle. Four azimuth pieces tighten cancellation."""
    lo, hi = survey_limits()
    step = (hi.azimuth_deg - lo.azimuth_deg) / 4
    bounds = [
        box_errors(
            h,
            replace(lo, azimuth_deg=lo.azimuth_deg + i * step),
            replace(hi, azimuth_deg=lo.azimuth_deg + (i + 1) * step),
        )
        for i in range(4)
    ]
    return {degree: max(b[degree] for b in bounds) for degree in (h, h + 2)}
