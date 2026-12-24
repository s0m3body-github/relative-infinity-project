"""Exact real solid harmonics for one oriented heterogeneity acting on a tide."""

from fractions import Fraction as F
from functools import lru_cache
from math import prod
from gravity.static_fields.finite_gravity import rational

# Each key holds the x, y, z powers. Order is zonal, then cosine and sine for each m.
BASIS = {
    2: (
        {(0, 0, 2): 1, (2, 0, 0): F(-1, 2), (0, 2, 0): F(-1, 2)},
        {(1, 0, 1): 1},
        {(0, 1, 1): 1},
        {(2, 0, 0): 1, (0, 2, 0): -1},
        {(1, 1, 0): 2},
    ),
    3: (
        {(0, 0, 3): 1, (2, 0, 1): F(-3, 2), (0, 2, 1): F(-3, 2)},
        {(1, 0, 2): 4, (3, 0, 0): -1, (1, 2, 0): -1},
        {(0, 1, 2): 4, (2, 1, 0): -1, (0, 3, 0): -1},
        {(2, 0, 1): 1, (0, 2, 1): -1},
        {(1, 1, 1): 2},
        {(3, 0, 0): 1, (1, 2, 0): -3},
        {(2, 1, 0): 3, (0, 3, 0): -1},
    ),
}


def at(poly, direction):
    x, y, z = direction
    return sum(v * x**i * y**j * z**k for (i, j, k), v in poly.items())


def monomial_mean(powers):
    """Average of a Cartesian monomial on the sphere using finite index contractions."""
    if any(n % 2 for n in powers):
        return F(0)
    return F(
        prod(prod(range(1, n, 2)) for n in powers), prod(range(1, sum(powers) + 2, 2))
    )


def inner(a, b, axis=None):
    return sum(
        v
        * w
        * monomial_mean(
            tuple(i + j + int(k == axis) for k, (i, j) in enumerate(zip(p, q)))
        )
        for p, v in a.items()
        for q, w in b.items()
    )


def norm(poly):
    return inner(poly, poly)


@lru_cache
def sector_matrix(in_degree, out_degree, axis):
    """Orthogonally project n_axis times each input mode onto the output modes."""
    if axis not in (0, 1, 2):
        raise ValueError("Select x, y or z")
    return tuple(
        tuple(inner(q, p, axis) / norm(q) for p in BASIS[in_degree])
        for q in BASIS[out_degree]
    )


def addition(degree, direction):
    """Coefficients of P_l(observer direction dot tide direction)."""
    xyz = tuple(map(rational, direction))
    if sum(t * t for t in xyz) != 1:
        raise ValueError("A unit tide direction is required")
    return [at(p, xyz) / ((2 * degree + 1) * norm(p)) for p in BASIS[degree]]
