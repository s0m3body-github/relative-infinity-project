"""Finite spectral pixels and the frozen orbital-decay range for one optical preparation."""

from math import erf, pi, sqrt
from ..orbit import C_KMS, optical_decay


def gaussian_bin(low, high, centre, sigma, *, error_function=erf):
    """Mean of a unit-area Gaussian over a pixel, in inverse wavelength units."""
    scale = sqrt(2) * sigma
    return (
        error_function((high - centre) / scale) - error_function((low - centre) / scale)
    ) / (2 * (high - low))


def spin_interval(k1, k2, incl, r1, r2, rule):
    return tuple(optical_decay(k1, k2, incl, r1, r2, s)[rule] * 1e12 for s in (1, 0))


def circular_eclipse_delay(period_s, primary_kms, secondary_kms):
    """Secondary minimum minus primary minimum minus half a period, using positive amplitudes."""
    return period_s * (secondary_kms - primary_kms) / (pi * C_KMS)


def eccentricity_projection(period_s, extra_delay_s):
    """First-order e cos(omega) giving the specified extra eclipse delay."""
    return pi * extra_delay_s / (2 * period_s)
