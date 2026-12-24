"""Finite retarded Dirac-current moments for an unquenched hydrogenic 2s ion."""

from fractions import Fraction as F
from functools import cache

from foundations.finite_math.relative_infinity_toolkit_v02 import exp_interval, log_interval
from gravity.quantum_exchange.hydrogen_source import atom
from gravity.spherical_collapse.exterior.interval import I

from . import ions


def _power(base, exponent):
    """Positive real power using monotone, outward log and exponential enclosures."""
    tol = F(1, I.unit)
    log = I(log_interval(base.low, tol)["low"], log_interval(base.high, tol)["high"])
    arg = exponent * log
    return I(exp_interval(arg.low, tol)["low"], exp_interval(arg.high, tol)["high"])


def dirac_levels(z):
    """Point-nucleus 1s, 2s Dirac energies and the gap in electron rest units."""
    if not isinstance(z, int) or not 0 < z * atom.ALPHA < 1:
        raise ValueError("A positive subcritical integer nuclear charge is required.")
    s = I(z * atom.ALPHA)
    gamma = (1 - s * s).sqrt()
    e2 = ((1 + gamma) / 2).sqrt()
    k = (s * s / (1 + gamma)) * (1 - 1 / (2 * (1 + e2)))
    return gamma, e2, k


@cache
def magnetic_rate(z, terms=9):
    """M1 inverse seconds between outward endpoints, conditional on the point-Coulomb law."""
    gamma, e2, k = dirac_levels(z)
    if not isinstance(terms, int) or terms < 1:
        raise ValueError("Supply at least one signed term of the photon kernel.")
    s = I(z * atom.ALPHA)
    # In x = Z alpha m_e c r / hbar, the radial decays are 1 and lambda2.
    lambda2 = 1 / (2 * e2)
    decay = 1 + lambda2
    a = 2 * gamma + 1
    c = -s / (1 + gamma)
    b = (lambda2 - (1 + e2) / (1 + gamma)) / (gamma + s * s * lambda2 / (1 + e2))
    d = -s * lambda2 * b / (1 + e2)
    norm1 = 1 + c * c
    norm2 = norm1 + (b + c * d) * a / lambda2 + (b * b + d * d) * a * (a + 1) / (4 * lambda2 * lambda2)
    norm = _power(2 * lambda2.sqrt() / decay, a) / (norm1 * norm2).sqrt()

    # The normalized gamma moment includes the Taylor power and its factorial.
    step = k / (s * decay)
    linear = d + c * b
    absolute_linear = max(abs(linear.low), abs(linear.high))
    moment, total = I(1), I(0)
    for p in range(1, 2 * terms + 2):
        moment = moment * step * (a + p - 1) / p
        if p % 2:
            mean_x = (a + p) / decay
            weight = moment / (p + 2)
            if p == 2 * terms + 1:
                # Absolute Taylor remainder integrated over the entire radial domain.
                error = (weight * (-2 * c + absolute_linear * mean_x)).high
                break
            total += (-1)**(p // 2) * weight * (2 * c + linear * mean_x)
    amplitude = norm * (total + I(-error, error))
    low, high = amplitude.low, amplitude.high
    min_square = 0 if low <= 0 <= high else min(low**2, high**2)
    # Square exact endpoints before dimensional conversion, even for hydrogen.
    scale = 8 * atom.ALPHA * atom.ME * atom.C**2 / atom.H
    return (scale * atom.PI_LO * k.low * min_square,
            scale * atom.PI_HI * k.high * max(low**2, high**2))


@cache
def channels(z):
    """Inverse seconds for the corrected electric pair and single magnetic photon."""
    m1 = magnetic_rate(z)
    correction = 1 - F("0.6636") * (z * atom.ALPHA)**2
    pair = tuple(bound * correction for bound in ions.rate_bounds(z))
    return pair, m1


def channel_observable(pair, m1, kind):
    lo, hi = pair[0] + m1[0], pair[1] + m1[1]
    if kind == "rate_s":
        return lo, hi
    if kind == "magnetic_fraction":
        return m1[0] / (pair[1] + m1[0]), m1[1] / (pair[0] + m1[1])
    scale = {"lifetime_ns": 10**9, "lifetime_ps": 10**12}[kind]
    return scale / hi, scale / lo


def observable(z, kind):
    return channel_observable(*channels(z), kind)
