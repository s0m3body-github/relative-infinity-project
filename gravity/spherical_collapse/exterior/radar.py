"""Outward-enclosed round trips in falling coordinates, with a proper clock at fixed area."""

from dataclasses import dataclass
from fractions import Fraction as F
from functools import partial

from foundations.finite_math.relative_infinity_toolkit_v02 import log_interval
from gravity.spherical_collapse.collapse import (
    TICKS,
    response_slope,
    transported_ruler2,
    work,
)
from gravity.static_fields.finite_gravity import rational

from .clouds import MARKER, MIRROR, STATION, crossing_time, earliest_focus
from .interval import ZERO, I, advance

EMISSIONS = (0, 300, 600, 900, 1200)


def _relay(r, time, q, mass, law):
    """Return inward speed, outward radial ruler, and u times ∂T/∂q at fixed R."""
    initial = mass / q
    rest_ruler2 = 1 - initial
    if law == "saturated":
        u2 = rest_ruler2 - r / (4 * mass)
        u = u2.sqrt()
        join_u = (F(1, 2) - initial).sqrt()
        join_t = time - 8 * mass * (u - join_u)
        slope = (u / q) * (3 * join_t / 2 + 2 * mass / join_u) + 4 * (
            initial * initial
        ) * (1 - u / join_u)
    else:
        u2 = mass / r - initial
        u = u2.sqrt()
        slope = (r + 3 * time * u / 2) / q
    ruler2 = u2 + r / (4 * mass) if law == "ruler" else rest_ruler2
    return u, ruler2.sqrt(), slope, (ruler2 - u2).sqrt()


def _rates(direction, mass, law, r, time, q, outer_q, _clock):
    uo, bo, slope_o, norm_o = _relay(STATION, time, outer_q, mass, law)
    if direction == 0:
        dt = bo / norm_o
        dq = uo * dt / slope_o
        return 0, dt, dq, dq, 1
    u, ruler, slope, _ = _relay(r, time, q, mass, law)
    dt = 1 / (ruler - direction * u)
    return (
        direction,
        dt,
        (direction + u * dt) / slope,
        uo * dt / slope_o,
        norm_o * dt / bo,
    )


@dataclass(frozen=True)
class Echo:
    emission: int
    launch_time: I
    mirror_time: I
    return_time: I
    duration: I


def echo_train(cloud, law, cells, emissions=EMISSIONS):
    if law not in ("smooth", "saturated", "ruler"):
        raise ValueError("Unknown radial response.")
    mass = sum(m for _, m in cloud.cells(cells))
    start = crossing_time(mass, MARKER, STATION, law)
    if crossing_time(mass, cloud.surface, MIRROR, law).high >= start.low:
        raise ArithmeticError("The reflector must be outside the collapsing cloud.")
    station = (I(STATION), start, I(MARKER), I(MARKER), ZERO)
    prior = 0
    signals = []
    for tick in emissions:
        if not isinstance(tick, int) or tick < prior:
            raise ValueError("Give ordered, nonnegative emission ticks.")
        station = advance(
            partial(_rates, 0, mass, law), station, F(tick - prior, TICKS), cells
        )
        _, launch, q, outer_q, _ = station
        ray = (I(STATION), launch, q, outer_q, ZERO)
        leg = STATION - MIRROR
        ray = advance(partial(_rates, -1, mass, law), ray, leg, cells)
        assert ray[0].contains(MIRROR)
        bounce = ray[1]
        ray = advance(partial(_rates, 1, mass, law), (I(MIRROR), *ray[1:]), leg, cells)
        assert ray[0].contains(STATION) and ray[2].overlaps(ray[3])
        assert ray[1].high < earliest_focus().low
        signals.append(Echo(tick, launch, bounce, ray[1], ray[4] * TICKS))
        prior = tick
    return signals


def reference_ticks(law):
    """Stationary optical integral, evaluated independently of the falling relays."""
    if law == "smooth":
        argument = (STATION - 1) / (MIRROR - 1)
        additive, coefficient, norm2 = STATION - MIRROR, 1, 1 - 1 / STATION
    elif law == "saturated":
        argument = STATION / MIRROR
        additive, coefficient, norm2 = 0, 4, STATION / 4
    else:
        raise ValueError("This reference requires a stationary solution.")
    logarithm = log_interval(argument, F(1, 10**20))
    leg = additive + coefficient * I(logarithm["low"], logarithm["high"])
    return 2 * TICKS * I(norm2).sqrt() * leg


def optical_imbalance_squared(q, r, law):
    """Squared difference of the two unit-energy null Hessians at a vacuum event."""
    if law in ("smooth", "saturated"):
        return F(0)
    if law != "ruler":
        raise ValueError("Unknown radial response.")
    q, r = map(rational, (q, r))
    return (
        4
        * work(1, q, r)
        * (1 - response_slope(1 / r, True)) ** 2
        / (transported_ruler2(1, q, r, True) * r**4)
    )
