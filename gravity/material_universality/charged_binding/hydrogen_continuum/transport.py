"""Interval arithmetic for bound and recombination photons from the same material."""

from itertools import product

from clocks.solar_potential.hajduch_yb_solar import MASS_AU
from gravity.quantum_exchange.hydrogen_source.atom import virial_energies
from gravity.static_fields.finite_gravity import rational

AU_M = 149_597_870_700
SUN_M = 695_700_000


def coulomb_gaps(lapse, strength):
    """Compute separation and 1S–6P work in the dilated Coulomb orbitals, in reduced Hartrees."""
    n, z = rational(lapse), rational(strength)
    if n <= 0 or z <= 0:
        raise ValueError("Both lapse and Coulomb strength must be positive.")
    scale = n * z
    energies = []
    for level in ((1, 0), (6, 1)):
        kinetic, potential_energy = virial_energies(level)
        energies.append(scale**2 * kinetic / n + z * scale * potential_energy)
    ground, excited = energies
    return -ground, excited - ground


def energy_bracket(reference, bound, blue, *, wavelength_error=0, relative_shift=0, energy_error=0):
    """Bound I/(hν_ref). The two dimensionless allowances bound differential transfer and local energy shifts."""
    ref, line, short, pad, shift, energy = map(
        rational, (reference, bound, blue, wavelength_error, relative_shift, energy_error)
    )
    if not ref > line > short > pad >= 0 or not 0 <= shift < 1 or not 0 <= energy < 1:
        raise ValueError(
            "Require ordered positive wavelengths and fractional allowances below one."
        )
    # Each allowance bounds the multiplicative correction to the inferred
    # energy ratio, including any shift of the reference. Pad is per feature.
    return (
        (ref - pad) / (line + pad) * (1 - shift) * (1 - energy),
        (ref + pad) / (short - pad) * (1 + shift) * (1 + energy),
    )


def potential(earth_au=1, height_m=0):
    """Solar-only ΔΦ/c² from a terrestrial lab to a parcel above the nominal photosphere."""
    radius, height = rational(earth_au), rational(height_m)
    if radius <= 0 or height < 0:
        raise ValueError("A positive orbital radius and nonnegative formation height are required.")
    return MASS_AU * (1 / radius - AU_M / (SUN_M + height))


def secant(solar, lab, delta_u):
    """All corners matter when Δr brackets zero and the potential is negative."""
    sun, earth, u = (tuple(map(rational, v)) for v in (solar, lab, delta_u))
    if not (0 < sun[0] <= sun[1] and 0 < earth[0] <= earth[1] and u[0] <= u[1] < 0):
        raise ValueError(
            "Use positive ordered energy ratios and a strictly negative ordered potential interval."
        )
    slopes = [(s / e - 1) / d for s, e, d in product(sun, earth, u)]
    return min(slopes), max(slopes)


def endpoint_family(u, delta_u, secant_slope, extra_slope):
    """Return a positive ratio on the interval and its derivative for any extra slope."""
    u, d, s, a = map(rational, (u, delta_u, secant_slope, extra_slope))
    if d >= 0 or not d <= u <= 0 or 1 + s * d <= 0:
        raise ValueError("The two endpoints must have positive ratios and d <= u <= 0.")
    t = a * u * (1 - u / d)
    factor = 1 + t + t * t
    return (1 + s * u) * factor, s * factor + (1 + s * u) * (1 + 2 * t) * a * (1 - 2 * u / d)


def local_slope_interval(slopes, delta_u, max_curvature):
    """If |g''| <= K, the derivative at Earth differs from a measured secant by at most K|Δu|/2."""
    low, high = map(rational, slopes)
    far, near = map(rational, delta_u)
    k = rational(max_curvature)
    if low > high or not far <= near < 0 or k < 0:
        raise ValueError(
            "Require ordered slopes, a negative potential interval and nonnegative curvature."
        )
    pad = -k * far / 2
    return low - pad, high + pad
