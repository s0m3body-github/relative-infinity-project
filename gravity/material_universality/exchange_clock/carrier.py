"""Bidirectional light links and a resonant exchange create a massive phase branch."""

from fractions import Fraction as F

from gravity.spherical_collapse.exterior.interval import I
from gravity.static_fields.finite_gravity import rational
from simulator.local import rotation

from .ports import exact_root


def finite_clock(mass_turns, momentum_turns):
    # The project rotation produces exact unit vectors with certified angular accuracy.
    ca, sa = rotation(mass_turns, 40)
    cb, sb = rotation(momentum_turns, 40)
    sine_squared = 1 - (ca * cb) ** 2
    if not sine_squared:
        raise ValueError("The two quasienergy bands coincide at this point")
    velocity_squared = (ca * sb) ** 2 / sine_squared
    proper = 1 - velocity_squared
    mass_clock = (sa * cb) ** 2 / sine_squared
    return {
        "group_velocity_squared": velocity_squared,
        "proper_rate_squared": proper,
        "mass_clock_squared": mass_clock,
        "velocity_identity": proper - sa**2 / sine_squared,
        "clock_identity": mass_clock - cb**2 * proper,
    }


def dispersion_certificate(tolerance, duration=1, frequency_bound=4):
    tol, T, L = map(rational, (tolerance, duration, frequency_bound))
    if min(tol, T, L) <= 0:
        raise ValueError("Positive tolerance, duration and frequency bound required")
    n = 1
    while T * L / n > 1 or T**3 * L**3 / (2 * n * n) > tol:
        n *= 2
    return {
        "steps": n,
        "duration": T,
        "frequency_bound": L,
        "total_phase_bound": T**3 * L**3 / (2 * n * n),
    }


def flux_at_jump(u, v):
    """Match the two streaming amplitudes. Inputs are small/large spinor components."""
    backward = 1 / u
    reflected = (v - u) / (backward - v)
    transmitted = 1 + reflected
    incoming = 1 - u * u
    return reflected * reflected * (
        backward * backward - 1
    ) / incoming, transmitted * transmitted * (1 - v * v) / incoming


def interface():
    # Time is calibrated on the fully open upper clock. Each proper width is 1/8.
    n = exact_root(F(169, 225))
    gamma = F(13, 12)
    upper_v = F(5, 13)
    delays = []
    light = F(1, 8) * (1 + 1 / n)
    for mass in (F(2), F(3)):
        energy = gamma * mass
        lower_p = exact_root(energy**2 - (mass * n) ** 2)
        lower_v = lower_p / energy
        time = F(1, 8) * (1 / upper_v + 1 / (n * lower_v))
        delays.append(n * (time - light))
    proper = F(1, 8) * (1 / (gamma * upper_v) + 1 / (gamma / n * lower_v))
    u = exact_root((1 - upper_v) / (1 + upper_v))
    v = exact_root((1 - lower_v) / (1 + lower_v))
    r, t = flux_at_jump(u, v)
    return {
        "clock_ratio": n,
        "delays": delays,
        "clock_history": proper,
        "reflected_flux": r,
        "transmitted_flux": t,
        "total_flux": r + t,
        "upper_speed": upper_v,
        "lower_speed": lower_v,
    }


def sin_small(x):
    """Outward bound for a positive small angle using a decreasing alternating series."""
    x = rational(x)
    if not 0 < x <= 1:
        raise ValueError("Angle must be in (0,1] radians")
    term = value = x
    k = 1
    while True:
        term *= -x * x / ((2 * k) * (2 * k + 1))
        if abs(term) < F(1, 1 << 100):
            return I(min(value, value + term), max(value, value + term))
        value += term
        k += 1


def lattice_interface(cadence, mass):
    """Stationary finite transfer, with the same measured incident group speed at each mass."""
    h, m = map(rational, (cadence, mass))
    n = F(13, 15)
    gamma = F(13, 12)
    v0 = F(5, 13)
    if min(h, m) <= 0:
        raise ValueError("Require a positive mass and cadence")
    sin_energy = sin_small(m * h) * gamma
    if sin_energy.high >= 1:
        raise ValueError("Incident group speed falls outside the principal band")
    lower_mass = sin_small(m * n * h) / sin_energy
    v1 = (1 - lower_mass * lower_mass).sqrt()
    u = I(F(2, 3))
    v = lower_mass / (1 + v1)
    reflected, transmitted = flux_at_jump(u, v)
    light = F(1, 8) * (1 + 1 / n)
    delay = n * (F(1, 8) * (I(1 / v0) + 1 / (n * v1)) - light)
    return {
        "lower_speed": v1,
        "delay": delay,
        "reflection": reflected,
        "transmission": transmitted,
        "flux_sum": reflected + transmitted,
    }


def interface_front(refinement, mass):
    """Earliest receiver event for a single right-moving pulse on aligned optical sites."""
    m = rational(mass)
    if not isinstance(refinement, int) or refinement < 1 or m < 0:
        raise ValueError("Require a positive integer refinement and nonnegative mass")
    cadence = F(1, 104 * refinement)
    cells = [13 * refinement, 15 * refinement]
    lapse = F(13, 15)
    probability = I(1)
    for n, steps in zip((1, lapse), cells, strict=True):
        if m:
            sine = sin_small(m * n * cadence)
            right_probability = 1 - sine * sine
            # Only the path with one rightward shift every tick can arrive this early.
            while steps:
                if steps % 2:
                    probability *= right_probability
                right_probability *= right_probability
                steps //= 2
    return {
        "cells": cells,
        "first_tick": sum(cells),
        "receiver_first_clock": lapse * sum(cells) * cadence,
        "first_probability": probability,
    }
