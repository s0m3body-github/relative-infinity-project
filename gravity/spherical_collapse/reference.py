"""Independent GR clock record from the dust cycloid and Schwarzschild light travel."""

from fractions import Fraction as F
from functools import cache
from math import isqrt

from foundations.finite_math.relative_infinity_toolkit_v02 import log_interval
from gravity.field_equations.hajduch import pi_bounds
from gravity.orbits.finite_free_fall import atan_bounds
from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational

from .collapse import DETECTOR, LAST_EMISSION, RELEASE, Pulse, rounded

SCALE = 10**17
PI = pi_bounds(100 * SCALE)
ROOT = root_bounds(F(RELEASE), SCALE)
CLOCK = root_bounds(1 - F(1, DETECTOR), SCALE)
HORIZON_Y = isqrt(RELEASE - 1)
assert HORIZON_Y**2 == RELEASE - 1


def interior_light_span(cells):
    """Conformal flight time from the center to the surface in homogeneous dust."""
    if not isinstance(cells, int) or cells < 1:
        raise ValueError("Supply a positive number of interior shells.")
    low, high = F(0), F(0)
    for i in range(cells):
        a, b = F(i, cells * HORIZON_Y), F(i + 1, cells * HORIZON_Y)
        step = atan_bounds((b - a) / (1 + a * b), PI, SCALE * cells)
        low += step[0]
        high += step[1]
    return rounded(low, high, SCALE)


def center_boundary_time(cells=16):
    chi = atan_bounds(F(1, HORIZON_Y), PI, SCALE)
    flight = interior_light_span(cells)
    eta = PI[0] - 2 * chi[1] - flight[1], PI[1] - 2 * chi[0] - flight[0]
    offset = F(3 * RELEASE - 4, 2)  # sin(3 chi) contribution for this radial null ray
    return rounded(
        offset + RELEASE * ROOT[0] * eta[0] / 2,
        offset + RELEASE * ROOT[1] * eta[1] / 2,
        SCALE,
    )


def proper_time(y):
    a, b = atan_bounds(y, PI, SCALE)
    extra = y / (1 + y * y)
    return rounded(
        RELEASE * ROOT[0] * (a + extra), RELEASE * ROOT[1] * (b + extra), SCALE
    )


def receiver_time(y):
    a, b = atan_bounds(y, PI, SCALE)
    k = HORIZON_Y
    log = log_interval(k * k * (1 + y * y) / (k - y) ** 2, F(1, SCALE))
    radius = RELEASE / (1 + y * y)
    extra = k * RELEASE * y / (1 + y * y) + RELEASE - radius
    return rounded(
        CLOCK[0] * (k * (RELEASE + 2) * a + extra + log["low"]),
        CLOCK[1] * (k * (RELEASE + 2) * b + extra + log["high"]),
        SCALE,
    )


@cache
def saturated_arrival(emission):
    """Analytic control for the alternative after its surface reaches R=2."""
    t = rational(emission)
    if not 0 <= t <= LAST_EMISSION:
        raise ValueError("Emission lies outside the specified surface-clock record.")
    join = proper_time(F(2))
    if t <= join[0]:
        return pulse(t).arrival
    if t <= join[1]:
        raise ArithmeticError("This emitter time overlaps the change of work law.")
    energy = root_bounds(1 - F(1, RELEASE), SCALE)
    span = 8 * energy[0] / 3, 8 * energy[1] / 3
    low = log_interval(span[0] / (span[1] + join[1] - t), F(1, SCALE))["low"]
    high = log_interval(span[1] / (span[0] + join[0] - t), F(1, SCALE))["high"]
    start = receiver_time(F(2))
    return rounded(start[0] + 8 * CLOCK[0] * low, start[1] + 8 * CLOCK[1] * high, SCALE)


@cache
def phase_at(emission):
    t = rational(emission)
    if not 0 <= t <= LAST_EMISSION:
        raise ValueError("Emission lies outside the specified surface-clock record.")
    if t == 0:
        return F(0), F(0)
    lo, hi = F(0), F(8)
    assert proper_time(hi)[0] > t
    while hi - lo > F(1, 10**13):
        mid = (lo + hi) / 2
        left, right = proper_time(mid)
        if t < left:
            hi = mid
        elif t > right:
            lo = mid
        else:
            slope = 2 * RELEASE * ROOT[0] / (1 + hi * hi) ** 2
            lo, hi = (
                max(lo, mid - (right - t) / slope),
                min(hi, mid + (t - left) / slope),
            )
            break
    return lo, hi


def central_surface(emission):
    """Arrival at the dust surface of a radial ray emitted at the center."""
    lo, hi = phase_at(emission)
    a, b = 1 / (ROOT[1] + HORIZON_Y), 1 / (ROOT[0] + HORIZON_Y)
    if hi * b >= 1:
        raise ValueError("The ray must reach the surface before dust focusing.")
    lo, hi = (lo + a) / (1 - lo * a), (hi + b) / (1 - hi * b)
    return (proper_time(lo)[0], proper_time(hi)[1]), (
        RELEASE / (1 + hi * hi),
        RELEASE / (1 + lo * lo),
    )


@cache
def pulse(emission):
    lo, hi = phase_at(emission)
    radius = RELEASE / (1 + hi * hi), RELEASE / (1 + lo * lo)
    if lo >= HORIZON_Y:
        return Pulse(radius, None)
    if hi >= HORIZON_Y:
        raise ArithmeticError("GR phase bracket contains the marginal event.")
    return Pulse(radius, (receiver_time(lo)[0], receiver_time(hi)[1]))
