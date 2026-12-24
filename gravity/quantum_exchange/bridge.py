"""Weak static matter coupling and the finite gravitational bound-state Hamiltonian."""

from fractions import Fraction as Q
from functools import lru_cache

from gravity.solar_free_fall.finite_work import cube_root_bounds
from gravity.static_fields.finite_gravity import rational
from quantum.electron_current.hajduch_electron_current import norm
from simulator.local import pi_interval
from simulator.protocols import rung_rate_ratio

C = 299792458
H = Q("6.62607015e-34")
NEUTRON_KG = Q("1.67492750056e-27")
PF2_G = Q("9.80507")
CORNER_CUBE_G = Q("9.804925")


def doublet_energy(state, baseline_j, one_photon_hz, occupation=1):
    """Mean total proper energy on the resonant doublet, with positive real exchange."""
    (ar, ai), (br, bi) = state
    if sum(map(norm, state)) != 1:
        raise ValueError("The doublet state must be normalized")
    gap = H * rational(one_photon_hz) * rung_rate_ratio(occupation)
    return rational(baseline_j) + gap * (ar * br + ai * bi)


def worldline_lagrangian(energy_j, potential, speed_squared):
    """Leading weak-field L in joules, with Φ increasing upward and v² in m²/s²."""
    return -rational(energy_j) * (
        1 + (rational(potential) - rational(speed_squared) / 2) / C**2
    )


def stationary_energy(energy_j, potential):
    return -worldline_lagrangian(energy_j, potential, 0)


def source_mass(energy_j):
    """kg. Exact slope in Φ, evaluated over a unit potential interval in m²/s²."""
    return stationary_energy(energy_j, 1) - stationary_energy(energy_j, 0)


def inertial_mass(energy_j):
    """kg. Twice the coefficient of v² in the same local action."""
    return 2 * (
        worldline_lagrangian(energy_j, 0, 1) - worldline_lagrangian(energy_j, 0, 0)
    )


@lru_cache(maxsize=64)
def level_bounds(level, cells_per_length=64, box=20):
    """Sturm brackets for the Dirichlet matrix -D² + x in dimensionless units."""
    s = cells_per_length
    if any(type(v) is not int or v < 1 for v in (s, box, level)):
        raise ValueError("Grid, box and level must be positive integers")
    sites = s * box - 1
    if level > sites:
        raise ValueError("The requested level exceeds the grid dimension")

    def count_below(energy):
        # Multiply H - energy*I by s*denominator. Positive scaling preserves signs.
        p, q = energy.as_integer_ratio()
        diagonal = (2 * s**3) * q - p * s
        bond_squared = (s**3 * q) ** 2
        previous, current = 0, 1
        previous_sign, changes = 1, 0
        for _ in range(sites):
            diagonal += q
            previous, current = current, diagonal * current - bond_squared * previous
            if current:
                sign = 1 if current > 0 else -1
                changes += sign != previous_sign
                previous_sign = sign
        return changes

    lo, hi = Q(0), Q(4 * s**2 + box)
    while hi - lo > Q(1, 10**8):
        mid = (lo + hi) / 2
        if count_below(mid) < level:
            lo = mid
        else:
            hi = mid
    return lo, hi


def frequency_bounds(lower, upper, g=PF2_G, cells_per_length=64, box=20):
    """Hz. Outward bounds include integer eigenvalue bisection and scale evaluation."""
    g = rational(g)
    if g <= 0 or not 0 < lower < upper:
        raise ValueError("Require an upward bound transition and positive g")
    first = level_bounds(lower, cells_per_length, box)
    last = level_bounds(upper, cells_per_length, box)
    pi_lo, pi_hi = pi_interval(64)
    # Same stationary matter energy supplies the passive force and the field source.
    rest_energy = NEUTRON_KG * C**2
    force = source_mass(rest_energy) * g
    base = force**2 / (8 * inertial_mass(rest_energy) * H)
    low_scale = cube_root_bounds(base / pi_hi**2, 10**12)[0]
    high_scale = cube_root_bounds(base / pi_lo**2, 10**12)[1]
    return low_scale * (last[0] - first[1]), high_scale * (last[1] - first[0])


def transition_hz(lower, upper, g=PF2_G, cells_per_length=64):
    lo, hi = frequency_bounds(lower, upper, g, cells_per_length)
    return (lo + hi) / 2
