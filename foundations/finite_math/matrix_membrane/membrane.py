"""One spherical membrane interaction, in area-normalized dimensionless units."""

from fractions import Fraction as F
from math import ceil, isqrt
from typing import NamedTuple

from gravity.quantum_exchange.source_constraints import commutator
from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational


class Coefficients(NamedTuple):
    fourth: F
    quadrupole_mass: F
    dipole_mass: F
    interaction: F


def casimir(n):
    if not isinstance(n, int) or n < 2:
        raise ValueError(
            "A nontrivial spherical spin representation has integer rank at least two."
        )
    return F(n * n - 1, 4)


def spin_sums(n):
    c = casimir(n)
    m = [F(2 * k - n + 1, 2) for k in range(n)]
    fourth = sum(z**4 for z in m) / (n * c * c)
    linear_mass = sum(z * z for z in m) / (n * c)
    weight = sum((2 * z + 1) ** 2 * (c - z * (z + 1)) for z in m) / (2 * n * c * c)
    return Coefficients(fourth, fourth - F(1, 9), linear_mass, weight)


def coefficients(n):
    c = casimir(n)
    fourth = F(1, 5) - 1 / (15 * c)
    return Coefficients(fourth, fourth - F(1, 9), F(1, 3), F(4, 15) - 1 / (5 * c))


def sufficient_rank(tolerance):
    eps = rational(tolerance)
    if eps <= 0:
        raise ValueError("The absolute tolerance must be positive.")
    return max(2, 1 + isqrt(ceil(1 + 4 / (5 * eps)) - 1))


def trace_pair(a, b):
    """Normalized trace of ab. This contraction survives a change of spin basis."""
    n = len(a)
    return F(sum(a[i][j] * b[j][i] for i in range(n) for j in range(n)), n)


def bracket_energy(a, b):
    bracket = commutator(a, b)
    return -trace_pair(bracket, bracket)


class Forces(NamedTuple):
    interaction: F
    force_a: F
    force_b: F
    leak_squared: F


def spin_axes(n):
    casimir(n)
    jz = [[F(0) for _ in range(n)] for _ in range(n)]
    jx = [[F(0) for _ in range(n)] for _ in range(n)]
    for k in range(n):
        jz[k][k] = F(2 * k - n + 1, 2)
        if k + 1 < n:
            jx[k + 1][k] = F(n - 1 - k, 2)
            jx[k][k + 1] = F(k + 1, 2)
    return jz, jx


def dipoles_close(n):
    z, x = spin_axes(n)
    return commutator(x, commutator(x, z)) == z and commutator(z, commutator(z, x)) == x


def half_event_bounds(panels, amplitude=1, coupling=1):
    """Bound the first time two equal dipoles, released at rest, reach half height."""
    a, g = rational(amplitude), rational(coupling)
    if not isinstance(panels, int) or panels < 1 or min(a, g) <= 0:
        raise ValueError("Use positive panel count, initial amplitude and coupling.")
    lower = upper = 0
    precision = 16 * panels**2
    for j in range(panels + 1):
        u = 1 - F(j**2, 2 * panels**2)
        lo, hi = root_bounds(4 / (1 + u + u**2 + u**3), precision)
        if j < panels:
            lower += lo
        if j > 0:
            upper += hi
    pref_lo, pref_hi = root_bounds(1 / g, precision)
    return lower * pref_lo / (panels * a), upper * pref_hi / (panels * a)


def direct_forces(n):
    """Contract both negative potential gradients with their shapes at unit amplitudes.

    Return positive restoring coefficients. Store Jx instead of Jx/sqrt(C)
    and cancel this normalization in the contractions.
    """
    c = casimir(n)
    a, jx = spin_axes(n)
    for k in range(n):
        a[k][k] = a[k][k] ** 2 / c - F(1, 3)
    force_a = commutator(jx, commutator(jx, a))
    force_b = commutator(a, commutator(a, jx))
    leak = [[force_a[i][j] - 3 * a[i][j] for j in range(n)] for i in range(n)]
    return Forces(
        bracket_energy(a, jx),
        trace_pair(a, force_a),
        trace_pair(jx, force_b),
        trace_pair(leak, leak),
    )


if __name__ == "__main__":
    for size in (2, 3, 8, 28, 29):
        print(size, coefficients(size))
    print(
        "First rank within 0.001 of the sphere interaction:",
        sufficient_rank(F(1, 1000)),
    )
    print(
        "First half-amplitude event at unit amplitude and coupling:",
        half_event_bounds(1024),
    )
