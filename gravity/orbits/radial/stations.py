"""Place by integrated clock-weighted proper length. Read only circumferences."""
from fractions import Fraction as F
from functools import lru_cache
import math

import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre


@lru_cache(None)
def rule(order):
    return roots_legendre(order)


def station(model, q, step, order):
    """Return local records and placement diagnostics for r0=1."""
    nodes, weights = rule(order)

    def distance(r):
        dr = (r-1)/2
        f, h, _, _ = model.field(q/(1+dr*(1+nodes)))
        return float(dr*np.dot(weights, f*h))

    if not 0 < q < 2:
        raise ValueError("invalid central load")
    # The Gauss nodes never sample the singular endpoint of the bracket.
    r = brentq(lambda x: distance(x)-step, q/2, 2., xtol=2e-15)
    f, h, _, _ = model.field(q/r)
    return dict(r=r, lapse=float(f), circumference=float(2*math.pi*r*h),
                residual=distance(r)-step)


def observe(model, q, z, order):
    if not 0 < z < 1:
        raise ValueError("invalid spacing")
    stations = [station(model, q, step, order) for step in (-z, 0., z)]
    a, b, c = (r["circumference"] for r in stations)
    radii = [r*model.field(q/r)[1] for r in (1-z, 1., 1+z)]
    return dict(q=q, z=z, stations=stations, contrast=(a+c)/b-2,
                spacing_error=max(abs(r["residual"]) for r in stations),
                equal_r=float((radii[0]+radii[2])/radii[1]-2))


def perturbed(model, error):
    """Only for the monotone, weak station triple in the protocol."""
    if not 0 <= error <= 1e-4:
        raise ValueError("outside declared calibration range")

    def extremum(step, sign):
        record = station(model, .2, step+sign*error, 64)
        u = .2/record["r"]
        if u*model.field(u)[3] >= 1:
            raise ValueError("nonmonotone circumference")
        return (1+sign*error)*record["circumference"]

    return [(extremum(-1/16, s)+extremum(1/16, s))/extremum(0., -s)-2
            for s in (-1, 1)]


def exponential(x):
    """Enclose exp(x) by 24 positive terms and a geometric tail."""
    if x < 0:
        lo, hi = exponential(-x)
        return 1/hi, 1/lo
    if x >= 1:
        raise ValueError(x)
    term = value = F(1)
    for k in range(1, 24):
        term *= x/k
        value += term
    return value, value+term*x/24/(1-x/25)


def exact_bounds():
    u, z = F(1, 5), F(1, 16)
    a, b = exponential(u/(1-z)-u), exponential(u/(1+z)-u)
    lower = tuple((1-z)*x+(1+z)*y-2 for x, y in zip(a, b))
    return lower[0], lower[1], u**2*z**2/((1+u/2)*((1-u/2)**2-z**2))


def enclosure():
    lo, _, hi = exact_bounds()
    return math.nextafter(float(lo), -math.inf), math.nextafter(float(hi), math.inf)


def certificate():
    """Exact enclosure under simultaneous independent placement and size errors."""
    lo, up, hi = exact_bounds()
    margins = []
    for eps in (F(1, 10**6), F(1, 10**4)):
        # |dR/ds| <= 1, R0 >= 1. Schwarzschild has unit slope and D = 0.
        minimum = (2+lo-2*eps)*(1-eps)/(1+eps)**2-2
        maximum = (2+2*eps)*(1+eps)/(1-eps)**2-2
        # Circumference errors alone can put even the largest contrast at zero.
        largest_low = (2+hi)*(1-eps)/(1+eps)-2
        margins.append(dict(error=float(eps), margin=float(minimum-maximum),
                            lower=float(minimum), reference_upper=float(maximum),
                            zero_reachable=largest_low <= 0))
    return dict(exponential=[str(lo), str(up)], one=str(hi), uncertainty=margins)
