"""Cubic link field, symmetric local dipoles and outgoing spontaneous emission."""

from fractions import Fraction as F
from functools import cache
from typing import NamedTuple

from gravity.quantum_exchange.hydrogen_source import atom
from gravity.spherical_collapse.exterior.interval import I
from gravity.static_fields.finite_gravity import rational
from quantum.electromagnetism.two_photon import magnetic

from . import hydrogen


def _shell(t):
    t = t if isinstance(t, I) else I(rational(t))
    if t.low < 0 or t.high >= 1:
        raise ValueError("The complete emission sphere must lie below the first zone face.")
    return t


def electric_weight(t):
    """Full solid-angle electric spectral weight, enclosed with two exact moments."""
    t = _shell(t)
    polynomial = 1 + t * (F(3, 10) + F(7, 40) * t)
    tail = t * t * t / (1 - t)
    return I(max(1, polynomial.low - tail.high / 3), polynomial.high + tail.high)


def magnetic_weight(t):
    """Full solid-angle weight for a magnetic dipole coupled to four adjacent faces."""
    t = _shell(t)
    polynomial = 1 - t * (F(3, 10) + F(11, 280) * t)
    tail = (t * t * t / (1 - t)).high
    return I(max(1 - t.high, polynomial.low - tail), polynomial.high + F(5, 4) * tail)


class Dipole(NamedTuple):
    gap_over_rest_energy: F
    photon_fraction: I
    shell_t: I
    at_spacing_ns: I
    lifetime_ns: I  # Includes every finer cell at the same physical inputs.


@cache
def dipole(z, spacing=1):
    """Rest-frame E1 lifetime. Spacing is in reduced electron Compton wavelengths."""
    spacing = rational(spacing)
    if z not in hydrogen.NUCLEAR_MASS_RATIOS or spacing <= 0:
        raise ValueError("Use hydrogen or helium-4 and a positive cell spacing.")
    nucleus = hydrogen.NUCLEAR_MASS_RATIOS[z]
    gap = F(3, 8) * (z * atom.ALPHA)**2 * nucleus / (1 + nucleus)
    recoil = gap / (1 + nucleus)
    photon_fraction = 2 / (1 + I(1 + 2 * recoil).sqrt())
    radius = spacing * gap * photon_fraction / 2
    t = radius * radius
    weight = electric_weight(t)
    phase_space = photon_fraction * photon_fraction * photon_fraction / (1 + recoil * photon_fraction)
    fine = I(hydrogen.point_dipole_lifetime(z)) / phase_space
    at_spacing = fine / weight
    return Dipole(recoil, photon_fraction, t, at_spacing, at_spacing.hull(fine))


@cache
def metastable(z, kind, spacing=1):
    """Same vacuum on the earlier fixed-nucleus 2s channels, for all finer spacings."""
    spacing = rational(spacing)
    if spacing <= 0:
        raise ValueError("Cell spacing must be positive.")
    pair, m1 = magnetic.channels(z)
    # Each energy share of the positive electric pair spectrum sees the link field.
    # Their two Jacobians together are bounded by the single full-gap Jacobian.
    pair_radius = spacing * F(3, 16) * (z * atom.ALPHA)**2
    t_pair = _shell(pair_radius**2)
    pair_factor = 1 / (1 - t_pair).sqrt()
    _, _, gap = magnetic.dirac_levels(z)
    radius = spacing * gap / 2
    m1_factor = magnetic_weight(I(0, (radius * radius).high))
    low, high = magnetic.channel_observable(
        (pair[0], pair[1] * pair_factor.high),
        (m1[0] * m1_factor.low, m1[1] * m1_factor.high),
        kind,
    )
    return I(low, high)
