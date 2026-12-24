"""Coherent two-electrode coupling and resonance scattering on intact channels."""

from fractions import Fraction as F

from gravity.static_fields.finite_gravity import rational


def pair_weights(cos_phase, imbalance=1, coherence=1):
    """Even and odd transition strengths for a normalized two-electrode profile."""
    c, b, visibility = map(rational, (cos_phase, imbalance, coherence))
    if not -1 <= c <= 1 or b < 0 or not 0 <= visibility <= 1:
        raise ValueError(
            "Use a phase cosine, a nonnegative amplitude ratio and a visibility."
        )
    contrast = 2 * b * visibility * c / (1 + b * b)
    return 1 + contrast, 1 - contrast


def band_ratio(band_edge, electrode):
    """Enclose the maximum staggered/smooth emission-rate ratio at fixed local bandwidth."""
    from gravity.spherical_collapse.exterior.interval import I

    x = rational(band_edge)
    if not 0 <= x < 1 or electrode not in ("point", "even"):
        raise ValueError(
            "Use a sub-edge bandwidth and a point or balanced even electrode."
        )
    if electrode == "point":
        return F(1), F(1)
    cosine = I(1 - x * x).sqrt()
    half_angle = I(x) / (1 + cosine)
    ratio = half_angle * half_angle
    return ratio.low, ratio.high


def resonant_probabilities(widths, loss=0):
    """On resonance, with an incident wave in the first of the travelling channels."""
    widths = tuple(map(rational, widths))
    loss = rational(loss)
    if not widths or min(*widths, loss) < 0 or sum(widths) + loss <= 0:
        raise ValueError("At least one material or radiation outlet must be open.")
    total = sum(widths) + loss
    scale = 4 * widths[0] / total**2
    probabilities = ((1 - 2 * widths[0] / total) ** 2, *(scale * g for g in widths[1:]))
    return probabilities, scale * loss


def dimer_response(detuning, exchange, coupling_squared):
    """Diagonal and off-diagonal susceptibility between the two site electrodes."""
    z, j, strength = map(rational, (detuning, exchange, coupling_squared))
    if z * z == j * j or strength < 0:
        raise ValueError("Use an off-pole detuning and nonnegative squared coupling.")
    scale = strength / (z * z - j * j)
    return scale * z, scale * j


def end_overlap(detuning, last_bond, parity):
    """Squared projected field per unit end-site intensity at an open imaginary hopping."""
    if parity not in (-1, 1) or not last_bond:
        raise ValueError("Use an even or odd two-site contact at a connected end.")
    imaginary = parity * rational(detuning) / rational(last_bond)
    return (1 + imaginary**2) / 2


def phase_power(turns, reflected):
    """Weak equal amplitudes at a quarter-wave spacing in the microwave apparatus."""
    from simulator.local import rotation

    cosine, _ = rotation(F(turns), bits=36)
    even, odd = pair_weights(cosine)
    return float(odd if reflected else even)
