"""Finite Coulomb resolvent for the 2s -> 1s electric-dipole photon pair."""

from fractions import Fraction as F
from functools import cache, lru_cache
from math import ceil, comb, factorial, floor, isqrt

from gravity.quantum_exchange.hydrogen_source import atom
from gravity.static_fields.finite_gravity import rational


@lru_cache(maxsize=1024)
def weighted_amplitude(omega, size):
    """Enclose w <1s|r (H_p-E_2+w)^-1 r|2s>, omitting the two radial normalizers."""
    w = rational(omega)
    if not 0 <= w <= atom.gap(2, 1) or size < 3:
        raise ValueError(
            "Use an emitted energy in the transition interval and at least three radial functions."
        )
    initial, _ = atom.radial((2, 0))
    ground, _ = atom.radial((1, 0))
    # Write P_2s as a sum of L_0^3(r)=1 and L_1^3(r)=4-r.
    a, b = initial[0] + 4 * initial[1], -initial[1]
    drive = (4 * a - 4 * b, -a + 6 * b, -2 * b)
    # The first row is divided by w. Its limit retains the degenerate 2p pole.
    upper = [F(-1)]
    solution = [drive[0] / 4]
    for n in range(1, size):
        lower = -n * w
        pivot = F(n, 2) + (2 * n + 4) * w - lower * upper[-1]
        rhs = w * drive[n] if n < len(drive) else 0
        solution.append((rhs - lower * solution[-1]) / pivot)
        upper.append(-(n + 4) * w / pivot)
    for n in reversed(range(size - 1)):
        solution[n] -= upper[n] * solution[n + 1]

    value = F(0)
    for n, coeff in enumerate(solution):
        norm = (n + 1) * (n + 2) * (n + 3)
        overlap = F(64 * (2 - n) * norm, 243 * 3**n)
        value += ground[0] * overlap * coeff
    # The residual has just one term proportional to phi_size/r.
    norm = (size + 1) * (size + 2) * (size + 3)
    error = abs(ground[0] * size * solution[-1]) * (isqrt(norm) + 1) / 2
    return value, error


def spectrum_bounds(share, size):
    """Dimensionless pair spectrum with the common radial and SI factors removed."""
    x = rational(share)
    if not 0 <= x <= 1:
        raise ValueError("A photon energy share must be between zero and one.")
    y = 1 - x
    gap = atom.gap(2, 1)
    a, error_a = weighted_amplitude(x * gap, size)
    b, error_b = weighted_amplitude(y * gap, size)
    center = abs(y * a + x * b)
    error = y * error_a + x * error_b
    return x * y * max(0, center - error) ** 2, x * y * (center + error) ** 2


def fourth_derivative_bound():
    """Bound derivatives of the pole-subtracted resolvent on the whole energy interval."""
    ratio = atom.gap(2, 1) / atom.gap(3, 2)
    # ||r u_1s|| ||r u_2s|| = sqrt(252) < 16 for unnormalized radial polynomials.
    deriv = [16] + [
        16 * factorial(k) * (ratio**k + 2 * ratio ** (k - 1)) for k in range(1, 5)
    ]
    square = [
        sum(comb(k, j) * deriv[j] * deriv[k - j] for j in range(k + 1))
        for k in range(5)
    ]
    return square[4] / 4 + 4 * square[3] + 12 * square[2]


@cache
def unit_rate_bounds(panels=256, size=20):
    """Outward bounds for the fixed-nucleus Z=1 pair decay rate, in inverse seconds."""
    if not isinstance(panels, int) or panels < 2 or panels % 2:
        raise ValueError(
            "Composite Simpson quadrature requires a positive even number of panels."
        )
    scale = 10**10
    lower = upper = 0
    for j in range(panels + 1):
        weight = 1 if j in (0, panels) else 4 if j % 2 else 2
        lo, hi = spectrum_bounds(F(j, panels), size)
        lower += weight * floor(lo * scale)
        upper += weight * ceil(hi * scale)
    quad_error = fourth_derivative_bound() / (180 * panels**4)
    divisor = 3 * panels * scale
    norm = atom.radial((1, 0))[1] * atom.radial((2, 0))[1]
    prefactor = (
        F(8, 27)
        * atom.ALPHA**8
        * atom.ME
        * atom.C**2
        / atom.H
        * atom.gap(2, 1) ** 5
        * norm
    )
    return prefactor * max(0, F(lower, divisor) - quad_error), prefactor * (
        F(upper, divisor) + quad_error
    )


def rate_bounds(z):
    if not isinstance(z, int) or z < 1:
        raise ValueError(
            "Use a positive integer nuclear charge for a one-electron ion."
        )
    return tuple(z**6 * v for v in unit_rate_bounds())
