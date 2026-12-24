"""A pure count difference and a dynamical, shift-invariant clock-rate coupling."""

import itertools
from fractions import Fraction as F

from gravity.static_fields.finite_gravity import rational


def mass_at_norm(mass, charge, norm, reference_norm):
    ratio = rational(norm) / rational(reference_norm)
    return rational(mass) + rational(charge) * (1 - ratio) / 2


def rate_mass(mass, charge, proper_rate, reference_rate):
    rate = rational(proper_rate) / rational(reference_rate)
    return mass_at_norm(mass, charge, rate**2, 1)


def local_action(dt, lapse, increment, mass, charge, capacity, reference_rate):
    """Stationary, spatially uniform clock in one cell. The internal level is part of mass."""
    rate = increment / (lapse * dt)
    local_mass = rate_mass(mass, charge, rate, reference_rate)
    return lapse * dt * (capacity * rate**2 / 2 - local_mass)


def lift(capacity, charge, upper_lapse=F(101, 100), mass=2):
    """Reversible endpoint work at fixed total clock momentum in two connected cells.

    Use units in which the initially calibrated proper clock frequency is one. A positive
    spring between neighboring clock phases admits uniform phase and coordinate rate.
    Its energy vanishes in both endpoint equilibria.
    """
    k, q, n, m = map(rational, (capacity, charge, upper_lapse, mass))
    if min(k, n, m) <= 0 or n == 1 or q < 0:
        raise ValueError(
            "Positive capacity, mass, and distinct positive lapse required; use nonnegative q"
        )
    bare = k * (1 + 1 / n)
    initial_inertia = bare + q
    final_inertia = bare + q / n
    momentum = initial_inertia
    v = momentum / final_inertia
    initial_energy = momentum**2 / (2 * initial_inertia) + m + q / 2
    final_energy = momentum**2 / (2 * final_inertia) + n * (m + q / 2)
    result = (final_energy - initial_energy) / (m * (n - 1))
    return {
        "work_ratio": result,
        "final_rate": v,
        "initial_energy": initial_energy,
        "final_energy": final_energy,
        "relative_work": final_energy - initial_energy,
        "total_shift_momentum": momentum,
        "convexity_bound": min(k, k / n),
        "rigid_rate_work_ratio": 1 + q / (2 * m) * (1 + 1 / n),
        "infinitesimal_release_ratio": 1 + q / m,
    }


def reference_changes():
    n = F(101, 100)
    m, q, k, gap = F(2), F(1, 10), F(4), F(1, 5)
    dt = F(3, 4)
    reference = F(1)
    ticks = dt

    def path_cost(path):
        return q * sum(y - x for x, y in itertools.pairwise(path))

    phase_paths = ((F(1), F(4, 3), F(2)), (F(1), F(5, 3), F(9, 5), F(2)))
    base = local_action(dt, n, ticks, m, q, k, reference)
    time_scale, clock_scale = F(7, 3), F(5, 2)
    # A clock calibration change scales its kinetic coefficient inversely with the
    # square of the new clock unit. Adding a constant leaves every increment fixed.
    rechart = local_action(time_scale * dt, n / time_scale, ticks, m, q, k, reference)
    recalibrate = local_action(
        dt, n, clock_scale * ticks, m, q, k / clock_scale**2, clock_scale * reference
    )

    def gap_at(lapse):
        return (
            local_action(dt, lapse, ticks, m, q, k, reference)
            - local_action(dt, lapse, ticks, m + gap, q, k, reference)
        ) / (lapse * dt)

    # Three cuts at 0,h,2h. The discrete momentum k_eff Delta chi/h is stationary.
    # With equal spatial phases the bond spring exerts no force on either cell.
    inertias = (k + q, k / n)
    cuts = ((0, 0), (dt, dt), (2 * dt, 2 * dt))
    residual = max(
        abs(c * (cuts[2][i] - 2 * cuts[1][i] + cuts[0][i]) / dt)
        for i, c in enumerate(inertias)
    )
    return {
        "path_difference": path_cost(phase_paths[0]) - path_cost(phase_paths[1]),
        "time_relabel_action_error": rechart - base,
        "clock_relabel_action_error": recalibrate - base,
        "proper_clock_rate_at_upper_site": ticks / (n * dt),
        "inverse_rate_at_upper_site": reference * n * dt / ticks,
        "uniform_tick_equation_residual": residual,
        "local_gap_difference": gap_at(n) - gap_at(1),
        "relative_mode_frequency_squared": sum(1 / c for c in inertias),
    }  # unit spring
