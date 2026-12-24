"""Virtual shear work of two elastic tides selects one radial moment of an oriented contrast."""

from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache

from gravity.static_fields.finite_gravity import rational
from .angular import BASIS, inner, monomial_mean
from .solid import love, radial_solution


def add_term(destination, powers, coefficient):
    destination[powers] = destination.get(powers, 0) + coefficient


def derivative(poly, axis):
    out = {}
    for powers, value in poly.items():
        degree = powers[axis]
        if degree:
            index = list(powers)
            index[axis] -= 1
            out[tuple(index)] = degree * value
    return out


@lru_cache
def strain(ell):
    """Polynomial Cartesian strain of a zonal tide with unit radial surface displacement."""
    H = BASIS[ell][0]
    a, b, _, _ = radial_solution(ell)
    displacement = []
    for i in range(3):
        comp = {}
        for idx, c in derivative(H, i).items():
            add_term(comp, idx, a * c / ell)
            for k in range(3):
                powers = list(idx)
                powers[k] += 2
                add_term(comp, tuple(powers), b * F(ell + 3, ell * (ell + 1)) * c)
        for idx, c in H.items():
            powers = list(idx)
            powers[i] += 1
            add_term(comp, tuple(powers), -2 * b * c / (ell + 1))
        displacement.append(comp)
    tensor = []
    for i in range(3):
        for j in range(3):
            part = defaultdict(F)
            for poly, axis in [(displacement[i], j), (displacement[j], i)]:
                for powers, c in derivative(poly, axis).items():
                    part[powers] += c / 2
            tensor.append({p: v for p, v in part.items() if v})
    return tensor


@lru_cache
def kernel(in_degree, out_degree, oriented=True):
    """Radial polynomial for 2 ε_out : ε_in normalized to its projected surface forcing."""
    denominator = inner(
        BASIS[in_degree][0], BASIS[out_degree][0], 2 if oriented else None
    )
    if not denominator:
        raise ValueError("The chosen angular work has zero projection")
    coeff = defaultdict(F)
    for left, right in zip(strain(in_degree), strain(out_degree)):
        for p, v in left.items():
            for q, w in right.items():
                powers = tuple(a + b for a, b in zip(p, q))
                angular = (powers[0], powers[1], powers[2] + int(oriented))
                coeff[sum(powers) + 2] += (
                    2 * v * w * monomial_mean(angular) / denominator
                )
    return {p: v for p, v in sorted(coeff.items()) if v}


def radial_moment(coeff, power=0, inner=0, outer=1):
    """Integrate the work against x^power between two fractional radii."""
    low, high = map(rational, (inner, outer))
    if not 0 <= low <= high <= 1 or not isinstance(power, int) or power < 0:
        raise ValueError(
            "Require a nonnegative integral power and fractional radii in [0,1]"
        )
    return sum(
        c * (high ** (n + power + 1) - low ** (n + power + 1)) / (n + power + 1)
        for n, c in coeff.items()
    )


def shear_gain(in_degree, out_degree, rigidity, power=1, inner=0, outer=1):
    """Coefficient per unit signed fractional shear amplitude on the specified shells."""
    q = rational(rigidity)
    h_in = love(in_degree, q)[0]
    k_out = love(out_degree, q)[1]
    return (
        -q
        * k_out
        * h_in
        * radial_moment(kernel(in_degree, out_degree), power, inner, outer)
    )


def finite_profile(midpoints, lipschitz):
    """Enclose the radial sensitivity from finite midpoint readings and a supplied slope bound."""
    samples = list(map(rational, midpoints))
    slope = rational(lipschitz)
    if not samples or slope < 0:
        raise ValueError("Supply finite material samples and a nonnegative slope bound")
    n = len(samples)
    coeff = kernel(2, 3)
    weighted = sum(
        v * radial_moment(coeff, inner=F(i, n), outer=F(i + 1, n))
        for i, v in enumerate(samples)
    )
    radius = slope * radial_moment(coeff) / (2 * n)
    return weighted - radius, weighted + radius
