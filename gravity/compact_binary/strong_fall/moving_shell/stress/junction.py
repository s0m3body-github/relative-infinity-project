"""Additive proper shell work and the first variation of an interior-clock echo."""

from fractions import Fraction as F
from math import comb, factorial

from foundations.finite_math.two_body_echo.radial import log_bounds
from gravity.spherical_collapse.exterior.interval import I
from gravity.static_fields.finite_gravity import rational

from .. import shell
from ..kick import response


def log_interval(t):
    return I(
        log_bounds(t.low, response.PRECISION)[0],
        log_bounds(t.high, response.PRECISION)[1],
    )


def layer(outer, inner, velocity):
    """G dm / proper radius between two static normal derivatives at common radial velocity."""
    a, b, v = map(rational, (outer, inner, velocity))
    if not 0 < a <= b <= 1:
        raise ValueError(
            "Use the outward increasing-radius branch 0 < b_outer <= b_inner <= 1"
        )
    if a == b:
        return I(0)
    if v == 0:
        return I((b * b - a * a) / 2)
    lo, hi = I(a * a + v * v).sqrt(), I(b * b + v * v).sqrt()
    return (b * hi - a * lo - v * v * log_interval((b + hi) / (a + lo))) / 2


def pulse_moment(power, length):
    """Exact integral of (length-s)^power times the quartic pressure pulse."""
    w = response.WIDTH
    return sum(
        comb(power, j)
        * length ** (power - j)
        * (-1) ** j
        * 60
        * w ** (j + 1)
        / ((j + 3) * (j + 4) * (j + 5))
        for j in range(power + 1)
    )


def clock(later=False, terms=7):
    if type(terms) is not int or terms < 1:
        raise ValueError("Use at least one Taylor coefficient")
    x = response.load()
    inertia = -log_interval(1 - x)
    beta = x / inertia
    nu = beta * (1 - 2 * x) / (1 - x)
    length = response.WIDTH if later else 2 * response.WIDTH
    if nu.low <= 0 or nu.high * length**2 >= 1:
        raise ValueError("The oscillatory enclosure requires a stable short pulse")

    def kernel(shift):
        value, coeff = I(0), I(1)
        for k in range(terms + 1):
            order = 2 * k + shift
            term = coeff * pulse_moment(order, length) / factorial(order)
            if k == terms:
                return beta * value.hull(value + term)
            value += term
            coeff = -coeff * nu

    displacement, velocity = kernel(1), kernel(0)
    return {
        "echo": shell.equal_echo(None) * displacement,
        "displacement": displacement,
        "velocity": velocity,
        "beta": beta,
        "nu": nu,
        "inertia_over_rest": response.exp(-x) * inertia / (x * (1 - x / 2)),
    }


def optical_curvature(load, half_span):
    """Three equidistant affine stations on an outward radial null ray in exponential vacuum."""
    x, h = map(rational, (load, half_span))
    if not (0 < h < 1 and 0 <= x < 1 - h):
        raise ValueError("All stations must be on the exterior increasing-area branch")

    def ratio(offset):
        return response.exp(I(x / (1 + offset) - x))

    difference = (1 + h) * ratio(h) + (1 - h) * ratio(-h) - 2
    lower = x**2 * h**2 * ratio(h) / (1 + h) ** 3
    upper = x**2 * h**2 * ratio(-h) / (1 - h) ** 3
    return {
        "second_difference": difference,
        "convexity_bounds": I(lower.low, upper.high),
        "einstein_vacuum": I(0),
        "G_dm_geometric_dradius": -(x**2) / 2,
    }
