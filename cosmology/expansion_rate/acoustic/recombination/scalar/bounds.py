"""Finite equilibrium proof and long-range terrestrial force of an electron-only scalar."""

from fractions import Fraction as F
from functools import lru_cache
from math import sqrt

from foundations.finite_math.relative_infinity_toolkit_v02 import log_interval
from gravity.material_universality.charged_binding.constants import ELECTRON_U
from gravity.material_universality.charged_binding.shells import (
    element_sums,
    mass_fractions,
)
from gravity.material_universality.records import observations, uncertainty


def equilibrium_masses(states, density):
    """Ground states of V(s) + n m(s), including both states at a crossing (c=1)."""
    if density < 0:
        raise ValueError("The particle density must be nonnegative.")
    energies = [(v + density * m, m) for v, m in states]
    minimum = min(energy for energy, _ in energies)
    return {m for energy, m in energies if energy == minimum}


def two_supply_energies(inverse_length):
    """Two finite positive energies, with number and radiation-like densities."""
    s = F(inverse_length)
    if s <= 0:
        raise ValueError("The inverse cell length must be positive.")
    return s**3 + s**4, 2 + 2 * s**3


@lru_cache(maxsize=2)
def charges(shells=True):
    # Fayet tables I/II, mass-weighted flight alloys, and his bulk Earth per u.
    ti, pt = F(".46061") * ELECTRON_U, F(".40357") * ELECTRON_U
    if shells:
        binding = mass_fractions(element_sums(), "ionization_eV")
        ti += binding["Ti alloy"]
        pt += binding["Pt alloy"]
    return F(".4870") * ELECTRON_U, ti, pt


def earth_eta(beta, *, shells=True):
    earth, ti, pt = charges(shells)
    b2 = beta**2
    return 2 * b2 * earth * (ti - pt) / (1 + b2 * earth * (ti + pt))


def flight_limit():
    record = observations()["Ti-Pt"]
    observed = float(record["eta"]) * 1e-15
    error = uncertainty(record) * 1e-15
    upper = observed + 1.96 * error
    earth, ti, pt = map(float, charges())
    beta = sqrt(upper / (earth * (2 * (ti - pt) - upper * (ti + pt))))
    return observed, error, upper, beta


def eta_floor(q, redshift_ceiling):
    """Outward lower bound under the stated kinetic budget and conservative charges."""
    q, z = F(q), F(redshift_ceiling)
    if q <= 0 or z <= 0:
        raise ValueError(
            "A positive mass and a positive lookback redshift are required."
        )
    ratio_log = log_interval(max(q, 1 / q), F(1, 10**12))["low"]
    duration_log = log_interval(1 + z, F(1, 10**12))["high"]
    b2 = ratio_log**2 / (6 * duration_log**2)
    # Lower effective Earth abundance .46 per u. Dropping alloy binding reduces
    # the charge difference and increases its sum for the measured Ti/Pt pair.
    _, ti, pt = charges(shells=False)
    earth = F(".46") * ELECTRON_U
    return 2 * b2 * earth * (ti - pt) / (1 + b2 * earth * (ti + pt))
