"""Causal control with conserved geometric mass and an additional radial clock response."""

from fractions import Fraction as F
from functools import cache

from foundations.finite_math.relative_infinity_toolkit_v02 import log_interval
from gravity.orbits.finite_free_fall import atan_bounds
from gravity.spherical_collapse.collapse import TICKS

from .clouds import MARKER, MIRROR, PI, SCALE, STATION
from .diamonds import fourth_radius
from .interval import I, advance
from .radar import reference_ticks

TRIGGER = F(7, 5)
STRENGTH = F(1, 16)


def _log(interval):
    return I(
        log_interval(interval.low, F(1, SCALE))["low"],
        log_interval(interval.high, F(1, SCALE))["high"],
    )


def _retarded_release(q, r):
    y = I(q / r - 1).sqrt()
    k = I(q - 1).sqrt()
    angle = I(atan_bounds(y.low, PI, SCALE)[0], atan_bounds(y.high, PI, SCALE)[1])
    return _log((k + y) / (k - y)) + k * ((q + 2) * angle + r * y) - r - _log(I(r - 1))


@cache
def front_time(cloud):
    """Retarded time of the outgoing surface signal relative to marker passage."""
    return _retarded_release(cloud.surface, TRIGGER) - _retarded_release(
        MARKER, STATION
    )


@cache
def _optical_span(r):
    return 2 * (STATION - r + _log(I((STATION - 1) / (r - 1))))


@cache
def _intercept(low_time, high_time):
    lo, hi = MIRROR, STATION
    for _ in range(44):
        mid = (lo + hi) / 2
        travel = _optical_span(mid)
        if travel.low > high_time:
            lo = mid
        elif travel.high < low_time:
            hi = mid
        else:
            # |d span/dR| = 2/A >= 2. Radius decreases with travel time.
            return (
                max(lo, mid - (high_time - travel.low) / 2),
                min(hi, mid + (travel.high - low_time) / 2),
            )
    return lo, hi


def _inverse_weight(r, age, strength):
    # Evaluated inside the compact response band after the outgoing signal.
    shape = 4 * (r - TRIGGER) * (STATION - r) / (STATION - TRIGGER) ** 2
    y2 = age * age
    return 1 + strength * shape * shape * y2 / (1 + y2)


def four_event_check(enabled, cells):
    """Intersect two incoming rays with outgoing fronts 0.1 retarded units apart."""
    strength = STRENGTH if enabled else 0

    def rates(r, age):
        return -(1 - 1 / r) / (2 * _inverse_weight(r, age, strength)), 1

    # Even at maximum inward speed 1/2 the lower ray stays above TRIGGER.
    inner, outer = [
        advance(rates, (I(r), I(1)), F(1, 10), cells)[0] for r in (MIRROR, STATION)
    ]
    return inner, outer, fourth_radius(1, MIRROR, inner, STATION)


def excess_bounds(cloud, emission, cells, strength=STRENGTH):
    """Enclose the extra return ticks by scalar comparison and monotone rectangle sums."""
    if not isinstance(cells, int) or cells < 1:
        raise ValueError("Use a positive number of quadrature cells.")
    if not isinstance(emission, int) or emission < 0:
        raise ValueError("Give a nonnegative proper emission tick.")
    strength = strength if isinstance(strength, I) else I(strength)
    if strength.low < 0:
        raise ValueError("This delay comparison requires a nonnegative response.")
    norm = I(1 - 1 / STATION).sqrt()
    initial = F(emission, TICKS) / norm - front_time(cloud)
    span = (STATION - MIRROR) / cells
    lower, upper = F(0), F(0)
    for j in range(cells + 1):
        radius = STATION - j * span
        z = initial + _optical_span(radius)
        amplitude = (
            4 * (radius - TRIGGER) * (STATION - radius) / (STATION - TRIGGER) ** 2
        ) ** 2
        weight = 2 * amplitude / (1 - 1 / radius)
        if j < cells:
            y2 = max(F(0), z.low) ** 2
            lower += strength.low * weight * y2 / (1 + y2)
        if j > 0:
            y2 = ((1 + strength.high) * max(F(0), z.high)) ** 2
            upper += strength.high * weight * y2 / (1 + y2)
    return TICKS * norm * span * I(lower, upper)


def echo(cloud, emission, cells, strength=STRENGTH):
    if not isinstance(cells, int) or cells < 1:
        raise ValueError("Use a positive number of radial cells.")
    if not isinstance(emission, int) or emission < 0:
        raise ValueError("Give a nonnegative proper emission tick.")
    strength = strength if isinstance(strength, I) else I(strength)
    if strength.low < 0:
        raise ValueError("Use a nonnegative surface response.")
    norm = I(1 - 1 / STATION).sqrt()
    start = F(emission, TICKS) / norm
    front = front_time(cloud)
    delay = front - start
    if delay.low >= _optical_span(MIRROR).high:
        return reference_ticks("smooth")
    if delay.high <= 0:
        lower = upper = STATION
        age = -delay
    else:
        lower, upper = _intercept(delay.low, delay.high)
        age = I(max(0, -delay.high), max(0, -delay.low))

    # A ray starting higher with the same initial age attains at least as large
    # a final age by scalar ODE comparison. Bracket uncertainty in the intercept.
    def active_ray(r, elapsed):
        return -1, 2 * _inverse_weight(r, elapsed, strength) / (1 - 1 / r)

    first = advance(active_ray, (I(lower), age), lower - MIRROR, cells)[1]
    last = (
        first
        if lower == upper
        else advance(active_ray, (I(upper), age), upper - MIRROR, cells)[1]
    )
    return TICKS * norm * (delay + I(first.low, last.high))
