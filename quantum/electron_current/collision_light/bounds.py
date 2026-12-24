"""Finite charge and photon bounds. All returned bounds use rational arithmetic."""

from fractions import Fraction as F
from quantum.electron_current.radiation.hydrogen import density_squares
from gravity.static_fields.finite_gravity import rational
from simulator.local import pi_interval


def closure(momentum):
    """Norm decomposition after one application of the unitary charge translation."""
    q = rational(momentum)
    elastic = (1 + q * q / 4) ** -4
    two_s, two_p = density_squares(q)
    return elastic, two_s, two_p, 1 - elastic - two_s - two_p


def omitted_above(momentum, threshold):
    """Upper bound on a single kick into target excitation energy >= threshold Hartree."""
    q, cut = rational(momentum), rational(threshold)
    if cut <= F(3, 8):
        raise ValueError("The threshold must exceed the retained n=2 excitation")
    _, s, p, rest = closure(q)
    return min(rest, (q * q / 2 - F(3, 8) * (s + p)) / cut)


def angular_intensity(xx, zz, xz, nx, nz):
    return xx + zz - xx * nx**2 - zz * nz**2 - 2 * xz * nx * nz


def photon_average(xx, zz, xz):
    return sum(
        angular_intensity(xx, zz, xz, i, k) for i, k in ((1, 0), (0, 0), (0, 1))
    ) * F(1, 3)


def density_error(degree):
    """Minimum worst-case error in any binary analyzer on replacing this state by a pure one."""
    return (1 - rational(degree)) / 2


def photon_window(b, periods=40000, half_width=1024, mass_share=1):
    """Enclose the transverse one-photon finite-time rate for a normalized internal current."""
    b, share = rational(b), rational(mass_share)
    if not (
        0 < b < 1
        and 0 < share <= 1
        and isinstance(half_width, int)
        and isinstance(periods, int)
        and 1 <= half_width < periods
    ):
        raise ValueError(
            "Use a positive subunit form scale and an interior integer photon band"
        )
    # x=omega/omega_0, omega_0*T=pi*periods. At fixed centre of mass each
    # internal current has its own spatial phase and the two amplitudes add.
    ports = [(c, b * c * c) for c in (share, 1 - share) if c]
    normal = sum(c / (1 + v) ** 2 for c, v in ports)
    weights = [(c / (1 + v) ** 2 / normal, v) for c, v in ports]

    def spectrum(x):
        return x * (sum(c / (1 + v * x * x) ** 2 for c, v in ports) / normal) ** 2

    # Uniform derivative bound on x in [0,2], including interference of the ports.
    curvature = (1 + b) ** 4 * (48 * b + 640 * b * b)
    pilo, pihi = pi_interval(54)
    # Convexity bounds the squared coherent sum by the weighted squared profiles.
    high = F(0)
    for weight, v in weights:
        split = 2
        octaves = 0
        while v * split * split < 1:
            split *= 2
            octaves += 1
        high += weight * (1 + v) ** 4 * (octaves + 1 / (8 * v**4 * split**8))
    # Outside the central interval, include both tails of the flat unit-area kernel.
    continuous = (2 * curvature + 4 + 8 * high) / (pilo**2 * periods)
    # Missing mass of both tails of the normalized, equally spaced flat spectrum.
    mesh = (F(4, half_width) + 2 * curvature * half_width / periods**2) / pilo**2
    unit = 10**19
    lower = upper = F(1, 2)
    for k in range(1, half_width + 1, 2):
        u = F(k, periods)
        pair = 2 * (spectrum(1 - u) + spectrum(1 + u)) / k**2
        lo = pair / pihi**2
        hi = pair / pilo**2
        lower += F((lo * unit).__floor__(), unit)
        upper += F((hi * unit).__ceil__(), unit)
    # The evaluated finite sum gives a sharper bound than the missing-mass estimate.
    evaluated = max(abs(lower - 1), abs(upper - 1))
    return dict(
        positive_weights=1 + 2 * ((half_width + 1) // 2),
        lower=lower,
        upper=upper,
        mesh_error=mesh,
        continuous_error=continuous,
        total_error=continuous + min(mesh, evaluated),
    )


def max_pair_transfer(hopping, contact):
    """Two-site singlet, split between singly occupied and symmetric double occupancy."""
    t, u = rational(hopping), rational(contact)
    if t == 0:
        return F(0)
    return 16 * t * t / (16 * t * t + u * u)


def analyzer_probability(stokes, axis):
    return (
        1 + sum(rational(s) * rational(a) for s, a in zip(stokes, axis, strict=True))
    ) * F(1, 2)


def planar_ray_average(xx, zz, xz):
    """Two diagonal rays have n_x^2=n_z^2=1/3 and opposite n_x*n_z."""
    intensities = [xx + zz - F(1, 3) * (xx + zz + 2 * sign * xz) for sign in (-1, 1)]
    return sum(intensities) * F(1, 2)


def encode_stokes(stokes):
    """Three bytes for the conditional state after a planar electric-dipole collision."""
    state = tuple(rational(s) for s in stokes)
    if len(state) != 3 or sum(s * s for s in state) > 1:
        raise ValueError("A physical Stokes vector lies in the closed unit ball")
    return bytes(((s + 1) * 255 / 2 + F(1, 2)).__floor__() for s in state)


def decode_stokes(encoded):
    """Project outward-rounded integer coordinates into the physical ball."""
    from math import isqrt

    if not isinstance(encoded, bytes) or len(encoded) != 3:
        raise ValueError("Expected three bytes")
    numbers = [2 * b - 255 for b in encoded]
    squared = sum(n * n for n in numbers) << 32
    root = isqrt(squared)
    outward = root + (root * root < squared)
    divisor = max(255 << 16, outward)
    return tuple(F(n << 16, divisor) for n in numbers)


def byte_error():
    """Uniform absolute error for any one binary analyzer probability."""
    # 1.7321 exceeds sqrt(3). The last term covers outward integer radial normalization.
    return (F(17321, 10000) + F(1, 65536)) / 510
