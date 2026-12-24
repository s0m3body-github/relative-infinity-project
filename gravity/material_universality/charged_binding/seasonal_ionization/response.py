"""Local energy and sensitivity of the measured finite hydrogen ladders."""

from fractions import Fraction as F
from functools import lru_cache

from gravity.quantum_exchange.hydrogen_source.atom import virial_energies
from gravity.static_fields.finite_gravity import rational
from ..dynamics import short_range
from ..rydberg_transport.response import blind_tests, circular_bound, upper_weights


def two_level_limit(line20, line24):
    a, b = upper_weights(20, 24)
    return a * rational(line20) + b * rational(line24)


def field_weights(minus_slope, plus_slope):
    """Local intercept on two measured branches at one field, to first order."""
    m, p = map(rational, (minus_slope, plus_slope))
    if not m < 0 < p:
        raise ValueError("The branch derivatives must straddle zero")
    return p / (p - m), -m / (p - m)


def clock_ratio(nu12, nu26, limit_2s_f1, hyperfine_2s):
    """Ground centroid ionization divided by the 1S–6P centroid at one site and epoch."""
    nu12, nu26, limit, splitting = map(
        rational, (nu12, nu26, limit_2s_f1, hyperfine_2s)
    )
    return (nu12 + limit + splitting / 4) / (nu12 + nu26)


def potential_information(potentials, weights):
    """Weighted information in a slope after an arbitrary frequency origin is fitted."""
    pairs = [
        (rational(u), rational(w)) for u, w in zip(potentials, weights, strict=True)
    ]
    if not pairs or any(w <= 0 for _, w in pairs):
        raise ValueError("Supply at least one potential with positive weight")
    total = sum(w for _, w in pairs)
    center = sum(w * u for u, w in pairs) / total
    return sum(w * (u - center) ** 2 for u, w in pairs)


@lru_cache
def circular_energy(n, lapse=F(1)):
    """Coordinate energy from kinetic work and Coulomb exchange on the rescaled orbital."""
    lapse = rational(lapse)
    if lapse <= 0:
        raise ValueError("A static local patch needs a positive clock factor")
    kinetic, electric = virial_energies((n, n - 1))
    return lapse**2 * kinetic / lapse + lapse * electric


def circular_local_interval(n, lapse):
    return (circular_energy(n + 1, lapse) - circular_energy(n, lapse)) / lapse


@lru_cache
def optical_gains(n, min_ell=1):
    """2S-to-n photon energy change per unit ground threshold change for each allowed l."""
    if n < 3 or not 0 <= min_ell < n:
        raise ValueError("Require an allowed angular momentum in a manifold above 2S")
    profile = blind_tests()[1]
    weights = tuple(zip(profile["weights"], profile["inverse_ranges"], strict=True))

    def shift(level):
        return sum(c * short_range(level, 1 / b) for c, b in weights)

    initial = shift((2, 0))
    ground_binding = (
        profile["threshold"] / 2
    )  # unperturbed ground binding is half a Hartree
    return tuple(
        (shift((n, ell)) - initial) / ground_binding for ell in range(min_ell, n)
    )


@lru_cache
def circular_gain(n):
    """Fractional circular interval response per unit fractional threshold response."""
    profile = blind_tests()[1]
    change = sum(
        c * (circular_bound(n + 1, b) - circular_bound(n, b))
        for c, b in zip(profile["weights"], profile["inverse_ranges"], strict=True)
    )
    return change / circular_local_interval(n, F(1)) / profile["threshold"]


def stark_link_squared(n, ell, m):
    """Squared adjacent-l matrix element of z/(3n/2) at fixed n and m."""
    return F((n * n - ell * ell) * (ell * ell - m * m), 4 * ell * ell - 1)


@lru_cache
def parabolic_state(n, k, m):
    """Spherical probabilities and mean z/(3n/2) for the finite linear Stark matrix."""
    m = abs(m)
    if not 0 <= m < n or k not in range(-(n - 1 - m), n - m, 2):
        raise ValueError("Invalid magnetic or parabolic quantum number for this shell")
    previous, current, product = F(0), F(1), F(1)
    weights, dipole = [], F(0)
    for ell in range(m, n):
        weights.append(current**2 / product)
        previous, current = (
            current,
            k * current - stark_link_squared(n, ell, m) * previous,
        )
        if ell < n - 1:
            dipole += 2 * previous * current / product
        product *= stark_link_squared(n, ell + 1, m)
    assert current == 0  # terminal row of the exact finite eigenproblem
    norm = sum(weights)
    return tuple(w / norm for w in weights), dipole / norm
