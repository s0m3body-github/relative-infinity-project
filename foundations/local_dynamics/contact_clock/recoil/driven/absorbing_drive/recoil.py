"""Finite-recoil error from changes at each scattering vertex on the detector's past cone."""

from fractions import Fraction as Q
from functools import lru_cache

from foundations.finite_math.relative_infinity_toolkit_v02 import (
    exp_interval,
    log_interval,
)
from gravity.static_fields.finite_gravity import rational

from ..recoil_bound import Bounds


def scattering_state(fraction, absorbed, reflected, epsilon):
    """Exact sheet four-momentum in light-cone components divided by its original mass."""
    j, a, r, eps = map(rational, (fraction, absorbed, reflected, epsilon))
    if not 0 <= j <= 1 or min(a, r, eps) < 0:
        raise ValueError("Invalid integrated pulse, reflection, or energy ratio.")
    d = a + r
    plus = 1 + 2 * d * eps * j
    if not r or plus == 1:
        minus = (Q(1), Q(1))
    else:
        log = log_interval(plus, Q(1, 10**24))
        minus = (
            exp_interval(-r / d * log["high"], Q(1, 10**24))["low"],
            exp_interval(-r / d * log["low"], Q(1, 10**24))["high"],
        )
    return {
        "p_plus": plus,
        "p_minus": minus,
        "backward_doppler": tuple(v / plus for v in minus),
        "proper_internal_energy_per_E": (max(0, a * j - (d * j) ** 2 * eps / 2), a * j),
    }


@lru_cache(maxsize=2)
def detector_majorant(photon):
    """Bound a one-sided coasting clock functional and its velocity/path derivatives."""
    # Bounds fields are (value, velocity partial, material path derivative, mixed).
    one = Bounds(Q(1))
    x = Bounds(Q(1, 3), 0, 1)
    span = Bounds(Q(3), 0, 2)  # 3 minus vertex time, at least 2.
    leg = ((span + x * x * span.reciprocal(2)) * Bounds(Q(1, 2)))._replace(
        value=Q(1, 2)
    )
    radius = (one + x * x).root(Q(11, 10), 1)
    time_window = (radius + Bounds(2, 0, 2))._replace(value=Q(1))  # 2 - s - radius
    y = (one + leg)._replace(value=Q(3, 2))
    light_age = (span + y)._replace(value=Q(2))
    clock_age = (radius + time_window)._replace(value=Q(2))
    v = Bounds(Q(1), 0, 0) if photon else Bounds(Q(1, 1000), 1, 1)
    plus = one + v * v
    minus = Bounds(0) if photon else plus._replace(value=Q(1))

    def field(age, height):
        if photon:
            return (age + x).reciprocal(Q(2, 3))  # 1/(age +/- x).
        horizontal = x + v * age
        square = horizontal * horizontal + minus * height * height
        return square.root(3, Q(99, 100)).reciprocal(Q(99, 100))

    light = field(light_age, y)
    local = field(clock_age, one)
    start = (radius + v * x).reciprocal(Q(2, 3) if photon else Q(99, 100))
    return (
        Bounds(2) * leg * light
        + plus * time_window * local
        + plus * minus * time_window * time_window * local * local * local
        + plus * time_window * radius.reciprocal(1) * start
    )


def budget(epsilon):
    eps = rational(epsilon)
    if not 0 <= eps <= Q(1, 1000):
        raise ValueError("The fixed-gate recoil estimate requires E/(mc²) <= 1/1000.")
    m = detector_majorant(False)
    p = detector_majorant(True)
    # d and r are untransmitted and reflected energy per unit transmitted energy.
    d, r = Q(1, 40), Q(11, 10000)
    outer = m.e + m.ye + m.y + p.e
    reservoir = d * m.e + 2 * r * m.value + (d + r) * m.ye + (d + 2 * r) * m.y
    light = (d + r) * p.e + 2 * r * p.value
    recapture = r * (m.e + p.e) + 2 * r * (m.value + p.value)
    return 2 * eps * (outer + reservoir + light + recapture)
