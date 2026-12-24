"""Predict a spectroscopic gravity from shape and eclipse timing, without a stellar mass fit."""

from fractions import Fraction as F
from functools import cache
from itertools import product
from math import ceil, floor, log10, pi, radians, sin, sqrt

from gravity.spherical_collapse.exterior.interval import I
from simulator.comparison import Reading, paired_report
from .. import records as binary
from . import material, response

SOURCE = "https://doi.org/10.1038/s41586-019-1403-0"
TIMING = "https://arxiv.org/abs/2411.02238"
C = 299792458
# Shaw et al., ground-based ephemeris in their Eq. 1. Take positive magnitudes here.
P = F(".0048008034992") * 86400
DP = F(".0000000000013") * 86400
LOSS = F("2.36812e-11")
DLOSS = F(".00044e-11")
EXTERNAL = F("1e-15")


def shape_power(q, r1, r2):
    if min(q, r1, r2) <= 0:
        raise ValueError("Both fractional radii and the mass ratio must be positive")
    a = sqrt(5 * (1 + q) * r1**3 / 4)
    b = sqrt(5 * (1 + 1 / q) * r2**3 / 4)
    taps = [(0.0, 0.5), (a, 0.5 * q / (1 + q)), (b, 0.5 / (1 + q))]
    return sum(material.power("0", 1.0, taps)) / 2


def decay_from_axis(period, q, axis):
    return -192 * pi / 5 * (2 * pi * axis / period) ** 5 * q / (1 + q) ** 2


def gravity_from_decay(period, q, r1, decay, factor):
    if decay >= 0 or min(period, q, r1, factor) <= 0:
        raise ValueError("Use positive geometry and a negative period derivative")
    speed = (-decay * (1 + q) ** 2 / (q * factor) * 5 / (192 * pi)) ** 0.2
    return 100 * C * (2 * pi / period) * speed / ((1 + q) * r1**2)


def ipow(x, n):
    if n == 0:
        return I(1)
    h = ipow(x, n // 2)
    result = h * h
    return result * x if n % 2 else result


@cache
def sin2_at(raw):
    fraction = F(raw % I.unit, I.unit)
    x = binary.PI * min(fraction, 1 - fraction)
    x2 = x * x
    term = total = x
    for k in range(1, 13):
        term = -term * x2 / ((2 * k) * (2 * k + 1))
        total += term
    return response.square(total.hull(total - term * x2 / (26 * 27)))


def sin2_on(x):
    a, b = sin2_at(x.a), sin2_at(x.b)
    lo = 0 if ceil(x.low) <= floor(x.high) else min(a.a, b.a)
    hi = I.unit if ceil(x.low - F(1, 2)) <= floor(x.high - F(1, 2)) else max(a.b, b.b)
    return I.raw(lo, hi)


def split(a, b, n):
    a, b = F(a), F(b)
    grid = [a + (b - a) * i / n for i in range(n + 1)]
    return [I(x, y) for x, y in zip(grid, grid[1:])]


@cache
def coefficient_boxes(cells):
    """Enclose q(1+q)^3 r1^10 times each response over the entire two-error shape box."""
    qs = split(".333", ".481", cells)
    hot = split(".133", ".145", cells)
    cool = split(".272", ".288", cells)
    full = qs[0].hull(qs[-1])
    radius = hot[0].hull(hot[-1])
    prompt = full * ipow(1 + full, 3) * ipow(radius, 10)
    combined = None
    for q in qs:
        f = q / (1 + q)
        factor = q * ipow(1 + q, 3)
        primary = [
            ((5 * (1 + q) * ipow(r, 3)).sqrt(), factor * ipow(r, 10)) for r in hot
        ]
        secondary = [(5 * (1 + 1 / q) * ipow(r, 3)).sqrt() for r in cool]
        for (u, norm), v in product(primary, secondary):
            # u and v are twice the time in orbital periods.
            t = 1 - f * sin2_on(u) - (1 - f) * sin2_on(v) - f * (1 - f) * sin2_on(u - v)
            cell = norm * t
            combined = cell if combined is None else combined.hull(cell)
    return prompt, combined


def fifth_floor(x):
    lo, hi = 0, 1
    while hi**5 <= x:
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**5 <= x:
            lo = mid
        else:
            hi = mid
    return lo


def required_gravity(coeff, period, power_loss):
    n = 2 * binary.PI / period
    g5 = 5 * power_loss * ipow(100 * C * n, 5) / (192 * binary.PI * coeff)
    return [fifth_floor(g5.low), fifth_floor(g5.high) + 1]


@cache
def gravity_report():
    (prompt, h) = coefficient_boxes(24)
    if h.a <= 0:
        raise ArithmeticError(
            "Refine shape boxes until the response is bounded away from zero"
        )
    period = I(P - 2 * DP, P + 2 * DP)
    loss = I(LOSS - 2 * DLOSS - EXTERNAL, LOSS + 2 * DLOSS + EXTERNAL)
    rad = loss * I(F(9, 10), 1)
    obs, sd = 7.75, 0.06
    # Outward integer ceiling for the two-error spectroscopic upper limit 10^7.87.
    observed_upper = ceil(10**7.87)
    assert (observed_upper - 1) ** 100 < 10**787 <= observed_upper**100
    q, r1, r2 = 0.395, 0.139, 0.280
    factor = shape_power(q, r1, r2)
    p = float(P)

    def score(coeff, s):
        gmin, gmax = required_gravity(coeff, period, rad)
        nominal = log10(gravity_from_decay(p, q, r1, -float(LOSS), s))
        return binary.band_score(
            nominal, (log10(gmin), log10(gmax)), (obs - 2 * sd, obs + 2 * sd)
        )

    trial, ref = score(h, factor), score(prompt, 1.0)
    # Disjoint outer bounds exclude the law on the whole input box. For a pass exhibit a joint set.
    assert (
        ref.metrics["observed_low"]
        <= ref.predictions[0]
        <= ref.metrics["observed_high"]
    )
    max_rad = (
        192
        * binary.PI
        * h
        * ipow(I(observed_upper) * period / (200 * C * binary.PI), 5)
        / 5
    )

    def velocities(s):
        v = (float(LOSS) * (1 + q) ** 2 / (q * s) * 5 / (192 * pi)) ** 0.2
        k2 = v * C / 1000 * sin(radians(84.146)) / (1 + q)
        return [q * k2, k2]

    result = paired_report(
        "j1539-material-surface-gravity",
        SOURCE,
        "Using eclipse timing and the shape-only light curve, predict the primary spectrum within two quoted gravity errors, allowing all two-marginal-error shapes, timing errors and zero to ten percent tidal decay.",
        "Prompt GR quadrupole with identical shape, eclipse timing and tidal allowance",
        "dex log10 surface gravity (cm/s²)",
        [Reading("Hot primary, Burdge et al. Figure 3a", obs, sd)],
        trial,
        ref,
        family="General relativity",
    )
    result.update(
        power=factor,
        shape=dict(
            r1=[r1, 0.003], r2=[r2, 0.004], q=[q, -0.031, 0.043], inclination_deg=84.146
        ),
        required_cgs=required_gravity(h, period, rad),
        observed_upper_cgs=observed_upper,
        nonradiative_fraction_lower=float(1 - max_rad.high / loss.low),
        old_timing=dict(
            period_s=414.7915404,
            decay=-2.373e-11,
            sd=0.005e-11,
            trial=log10(gravity_from_decay(414.7915404, q, r1, -2.373e-11, factor)),
            reference=log10(gravity_from_decay(414.7915404, q, r1, -2.373e-11, 1.0)),
        ),
        predicted_K1_K2_km_s=dict(
            material=velocities(factor),
            reference=velocities(1.0),
            measured=[[292, -283, 254], [961, -139, 178]],
        ),
        external_allowance_fs=1,
        coefficient_subboxes=24**3,
        sources=[SOURCE, TIMING, material.KELVIN],
    )
    return result
