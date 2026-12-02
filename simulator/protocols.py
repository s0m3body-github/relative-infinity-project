"""Laboratory preparation, exchange and readout using the same local update."""

from fractions import Fraction as Q
from itertools import product

from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational
from quantum.electron_current.hajduch_electron_current import ONE, norm

from .local import ZERO, exchange, phase_shift


def swap_population(cycles, bits=32):
    state = [ONE, ZERO]
    exchange(state, 0, 1, cycles, bits)
    return norm(state[0])


def ramsey_receiver(relative_turns, bits=32):
    # Vacuum, excitation at A, cavity photon, excitation at B.
    state = [ONE, ZERO, ZERO, ZERO]
    exchange(state, 0, 1, Q(1, 4), bits)  # driven pi/2 at A
    exchange(state, 1, 2, Q(1, 2), bits)  # full swap A -> cavity
    exchange(state, 2, 3, Q(1, 2), bits)  # full swap cavity -> B
    phase_shift(state, 3, relative_turns, bits)
    exchange(state, 0, 3, Q(1, 4), bits)  # driven pi/2 at B
    return norm(state[3])


def rung_rate_ratio(photons, bits=32):
    """Norm of the summed one-excitation transfers in the symmetric doublet.

    In the labelled basis K|G> = sum_j |j> and K|j> = |G> after the
    two-level projection. Thus K squared on |G> counts the photons.
    """
    if type(photons) is not int or photons < 1:
        raise ValueError("An active doublet requires a positive integer occupation")
    if type(bits) is not int or bits < 1:
        raise ValueError("bits must be a positive integer")
    lo, hi = root_bounds(Q(photons), 1 << (bits + 8))
    return (lo + hi) / 2


def first_swap_duration(one_photon_duration, photons, bits=32):
    """First resonant population maximum, in the same units as the calibration."""
    duration = rational(one_photon_duration)
    if duration <= 0:
        raise ValueError("The one-photon calibration duration must be positive")
    return duration / rung_rate_ratio(photons, bits)


def two_photon_probabilities(first_cycles, second_cycles, bits=32, *, stage_survival=1):
    """Independent drive pulses implement X with probability eta, otherwise identity."""
    eta = rational(stage_survival)
    if not 0 <= eta <= 1:
        raise ValueError("Stage survival is a probability")
    second_cycles = rational(second_cycles)
    second_doublet = second_cycles * rung_rate_ratio(2, bits)
    probabilities = [Q(0), Q(0), Q(0)]
    for first, second in product([True, False], repeat=2):
        weight = (eta if first else 1 - eta) * (eta if second else 1 - eta)
        if not weight:
            continue
        # Basis g0, e0, g1, e1, g2. Each resonant segment conserves excitation.
        state = [ONE, ZERO, ZERO, ZERO, ZERO]
        if first:
            exchange(state, 0, 1, Q(1, 2), bits)
        exchange(state, 1, 2, first_cycles, bits)
        if second:
            exchange(state, 0, 1, Q(1, 2), bits)
            exchange(state, 2, 3, Q(1, 2), bits)
        exchange(state, 1, 2, second_cycles, bits)
        exchange(state, 3, 4, second_doublet, bits)
        for i, photons in enumerate([0, 0, 1, 1, 2]):
            probabilities[photons] += weight * norm(state[i])
    return tuple(probabilities)


def two_photon_target(first_cycles, second_cycles, efficiency):
    return float(
        two_photon_probabilities(
            first_cycles, second_cycles, stage_survival=efficiency
        )[2]
    )


def raised_clock_shift(radius, height, mass_length):
    """Higher/lower stationary clock ratio minus one from the finite shell solve."""
    from gravity.static_fields.hajduch_spherical import pulse_ratio, vacuum_shells

    lower, upper = vacuum_shells([radius, radius + height], mass_length)
    lo, hi = pulse_ratio(upper, lower, Q(1, 10**36))
    return (lo + hi) / 2 - 1
