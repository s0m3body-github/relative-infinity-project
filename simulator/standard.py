"""Analytic standard-theory predictions, independent of the simulator's finite update."""

from cmath import exp as complex_exp
from math import cos, pi, sin, sqrt

# Positive magnitudes from NIST DLMF Table 9.9.1, entries 1–6.
AIRY_ROOTS = (
    2.3381074105,
    4.0879494441,
    5.5205598281,
    6.7867080901,
    7.9441335871,
    9.0226508533,
)


def neutron_transition_hz(lower, upper, g, mass, planck):
    """Half-line quantum bouncer in a uniform Newtonian field and an ideal mirror."""
    if not 1 <= lower < upper <= len(AIRY_ROOTS):
        raise ValueError("Transition outside the tabulated spectrum")
    frequency_scale = (float(mass * g**2 / planck) / (8 * pi**2)) ** (1 / 3)
    return frequency_scale * (AIRY_ROOTS[upper - 1] - AIRY_ROOTS[lower - 1])


def swap_population(cycles):
    """Excited fraction in a resonant Jaynes–Cummings doublet, initially excited."""
    return cos(pi * float(cycles % 1)) ** 2


def fringe_mhz(detuning_mhz):
    """An ideal Ramsey analyser reads the beat against the local drive."""
    return abs(float(detuning_mhz))


def two_photon_target(first_cycles, second_cycles, efficiency):
    """Two flips must succeed, followed by swaps on the n=1 and n=2 rungs."""
    q1 = sin(pi * float(first_cycles % 1)) ** 2
    q2 = sin(pi * sqrt(2) * float(second_cycles)) ** 2
    return float(efficiency) ** 2 * q1 * q2


def first_swap_duration(one_photon_duration, photons):
    """Time of the first resonant maximum from the standard number-state matrix element."""
    return float(one_photon_duration) / sqrt(photons)


def raised_clock_shift(radius, height, mass_length):
    """Schwarzschild fractional increase at the upper clock; avoid sqrt(1+x)-1 cancellation."""
    x = float(
        2 * mass_length * height / ((radius - 2 * mass_length) * (radius + height))
    )
    return x / (1 + sqrt(1 + x))


def triangle_contrast(time_ns, phase):
    """Three Fourier modes in the phase-biased hopping ring of Roushan Eq. 2."""
    x = 2 * pi * 0.002 * time_ns
    theta = phase * pi / 6
    momenta = [2 * pi * m / 3 for m in range(3)]

    def occupation(site):
        amplitude = (
            sum(complex_exp(1j * (k * site - 2 * x * cos(theta - k))) for k in momenta)
            / 3
        )
        return abs(amplitude) ** 2

    return occupation(2) - occupation(1)
