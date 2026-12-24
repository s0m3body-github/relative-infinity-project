"""Finite force harmonics of the surveyed Hanford rotor, in peak piconewtons."""

import csv
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from pathlib import Path

from gravity.static_fields.compare_static_gravity import root_bounds
from simulator.local import rotation
from .moments import ShapeMoments, rounded, scale

DATA = Path(__file__).with_name("data")
ROOT_SCALE = 10**32


@dataclass(frozen=True)
class Apparatus:
    slug_mass: F
    slug_radius: F
    slug_length: F
    pair_radius: F
    triple_radius: F
    mirror_mass: F
    mirror_length: F
    mirror_radius: F
    flat_width: F
    rho: F
    azimuth_deg: F
    z: F
    G: F = F("6.67430e-11")


@lru_cache(maxsize=1)
def nominal():
    with (DATA / "survey.csv").open(newline="") as stream:
        return Apparatus(
            **{r["quantity"]: F(r["mean"]) for r in csv.DictReader(stream)}
        )


@lru_cache(maxsize=64)
def centre(rho, angle, z):
    pair = rotation(angle / 360, 56)
    unit = 10**12
    d = tuple(F(round(rho * v * unit), unit) for v in pair) + (z,)
    error = rho / F(2**56) + F(2, unit)
    return d, error


def indices(degree):
    for i in range(degree + 1):
        for j in range(degree - i + 1):
            yield (i, j, degree - i - j)


def lowered(index, axis, steps):
    return tuple(n - steps if k == axis else n for k, n in enumerate(index))


@lru_cache(maxsize=4)
def kernel(d, order, squared_radius=None, power=2):
    """Homogeneous force terms with the common factor |D|^(-power-1) removed."""
    square = sum(v * v for v in d) if squared_radius is None else squared_radius
    prev2, prev = {}, {(0, 0, 0): F(1)}
    terms = [{(0, 0, 0): d[0]}]
    for n in range(1, order + 1):
        cur, force = {}, {}
        for index in indices(n):
            linear = sum(d[a] * prev.get(lowered(index, a, 1), 0) for a in range(3))
            quad = sum(prev2.get(lowered(index, a, 2), 0) for a in range(3))
            cur[index] = -((2 * n + power - 1) * linear + (n + power - 1) * quad) / (
                n * square
            )
            force[index] = d[0] * cur[index] + prev.get(lowered(index, 0, 1), 0)
        terms.append(force)
        prev2, prev = prev, cur
    return terms


def amplitude(re, im):
    def squares(pair):
        a, b = pair
        return (0 if a <= 0 <= b else min(a * a, b * b)), max(a * a, b * b)

    r0, r1 = squares(re)
    i0, i1 = squares(im)
    return (
        root_bounds(F(r0 + i0), ROOT_SCALE)[0],
        root_bounds(F(r1 + i1), ROOT_SCALE)[1],
    )


def support_radius(radius, s):
    return (
        radius
        + root_bounds(s.slug_radius**2 + (s.slug_length / 2) ** 2, ROOT_SCALE)[1]
        + root_bounds(s.mirror_radius**2 + (s.mirror_length / 2) ** 2, ROOT_SCALE)[1]
    )


def tail_factor(q, order):
    return q ** (order + 1) * ((order + 2) / (1 - q) + q / (1 - q) ** 2)


def radial_tail(q, order, power):
    if power == 2:
        return tail_factor(q, order)
    decay = q * (1 + F(power, order + 2))
    if decay >= 1:
        raise ValueError("Increase the order to bound the power-law tail")
    return 2 * comb(order + 1 + power, power) * q ** (order + 1) / (1 - decay)


@dataclass(frozen=True)
class Certificate:
    partial: tuple
    quadratures: tuple
    full: tuple
    tail: F
    centre_error: F

    def error(self, degree):
        lo, hi = self.partial[degree]
        return max(self.full[1] - lo, hi - self.full[0])

    def order_for(self, tolerance):
        for degree in range(len(self.partial)):
            if self.error(degree) <= tolerance:
                return degree
        raise ValueError("Increase the certificate order for this tolerance")

    def vector_error(self, degree):
        diff = [
            (a - d, b - c)
            for (a, b), (c, d) in zip(
                self.quadratures[-1], self.quadratures[degree], strict=True
            )
        ]
        lo, hi = amplitude(*diff)
        margin = self.tail + self.centre_error
        return max(F(0), lo - margin), hi + margin


@lru_cache(maxsize=32)
def certify(harmonic, order=14, survey=None, power=2):
    if harmonic not in (2, 3) or type(order) is not int or order < 0:
        raise ValueError("Use harmonic 2 or 3 and a nonnegative integer degree")
    if power not in (1, 2, 3):
        raise ValueError("Supported radial force exponents are 1, 2 and 3")
    s = nominal() if survey is None else survey
    radius = s.pair_radius if harmonic == 2 else s.triple_radius
    if min(radius, s.slug_radius, s.slug_length, s.mirror_radius, s.mirror_length) < 0:
        raise ValueError("Shape dimensions must be nonnegative")
    if s.rho <= 0 or min(s.G, s.slug_mass, s.mirror_mass) <= 0:
        raise ValueError("Separation and masses must be positive")
    if (s.mirror_radius and not 0 < s.flat_width <= 2 * s.mirror_radius) or (
        not s.mirror_radius and s.flat_width
    ):
        raise ValueError("Incompatible mirror flats and radius")
    d, shift = centre(s.rho, s.azimuth_deg, s.z)
    rlo, rhi = root_bounds(sum(v * v for v in d), ROOT_SCALE)
    support = support_radius(radius, s)
    if support + shift >= rlo:
        raise ValueError("The source and receiver expansion regions must be disjoint")
    # Equal slugs add coherently. A positive-frequency Fourier coefficient is half a peak.
    strength = 2 * harmonic * s.G * s.mirror_mass * s.slug_mass * 10**12
    shapes = ShapeMoments(s)
    lower = [F(0), F(0)]
    upper = [F(0), F(0)]
    partial, quadratures = [], []
    for n, terms in enumerate(kernel(d, order, power=power)):
        if n >= harmonic and (n - harmonic) % 2 == 0:
            for (i, j, k), coefficient in terms.items():
                if k % 2:
                    continue
                moments = shapes.angular(i, j, k, radius, harmonic)
                for u, pair in enumerate(moments):
                    a, b = scale(pair, coefficient)
                    lower[u] += a
                    upper[u] += b
        lo, hi = amplitude((lower[0], upper[0]), (lower[1], upper[1]))
        partial.append(
            rounded(
                (
                    strength * lo / rhi ** (power + 1),
                    strength * hi / rlo ** (power + 1),
                ),
                10**18,
            )
        )
        pair = []
        for a, b in zip(lower, upper, strict=True):
            products = [
                strength * x / r ** (power + 1) for x in (a, b) for r in (rlo, rhi)
            ]
            pair.append(rounded((min(products), max(products)), 10**18))
        quadratures.append(tuple(pair))
    q = support / rlo
    tail = strength / rlo**power * radial_tail(q, order, power)
    centre_error = power * strength * shift / (rlo - support - shift) ** (power + 1)
    lo, hi = partial[-1]
    full = rounded(
        (max(F(0), lo - tail - centre_error), hi + tail + centre_error), 10**18
    )
    return Certificate(
        tuple(partial),
        tuple(quadratures),
        full,
        rounded((0, tail), 10**18)[1],
        rounded((0, centre_error), 10**18)[1],
    )
