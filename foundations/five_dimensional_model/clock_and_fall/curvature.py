"""Intrinsic spatial curvatures at the symmetry centre of antipodal source pairs."""

from gravity.compact_binary.strong_fall.moving_shell.kick.response import exp
from gravity.spherical_collapse.exterior.interval import I
from gravity.static_fields.finite_gravity import rational


def centre_curvatures(pair_masses, radius):
    """Mass length of each member on ±x, ±y, ±z. Plane order is yz, zx, xy."""
    masses = tuple(map(rational, pair_masses))
    radius = rational(radius)
    if len(masses) != 3 or min(masses) < 0 or radius <= 0:
        raise ValueError("Supply three nonnegative pair strengths and a positive coordinate radius.")
    total = sum(masses)
    potential = 2 * total / radius
    # Each antipodal pair contributes 2m (3 n nᵀ - identity) / radius³.
    hessian = [2 * (3 * mass - total) / radius**3 for mass in masses]
    exponential_factor = exp(I(-2 * potential))
    return {
        "exponential": tuple(k * exponential_factor for k in hessian),
        "balanced_charges": tuple(k / (1 + potential)**3 for k in hessian),
    }
