"""Isolated hydrogen calibrations in atomic units, independent of collision data."""

from fractions import Fraction
from math import comb, exp, factorial, fsum


def tail(n, l, radius):
    """Exact exponential-polynomial integral of |u_nl|² beyond a finite radius."""
    if not 0 <= l < n <= 3 or radius < 0:
        raise ValueError("Use a detected hydrogen shell and a nonnegative radius")
    degree = n - l - 1
    laguerre = [
        Fraction((-1) ** i * comb(n + l, degree - i), factorial(i))
        for i in range(degree + 1)
    ]
    x = 2 * radius / n
    factor = Fraction(factorial(degree), 2 * n * factorial(n + l))
    terms = []
    for i, a in enumerate(laguerre):
        for j, b in enumerate(laguerre):
            power = 2 * l + 2 + i + j
            incomplete = fsum(x**k / factorial(k) for k in range(power + 1))
            terms.append(float(factor * a * b * factorial(power)) * incomplete)
    return exp(-x) * fsum(terms)


def support(tolerance):
    if not 0 < tolerance < 1:
        raise ValueError("The omitted probability must lie between zero and one")
    radius = 4
    while max(tail(n, l, radius - 4) for n in (1, 2, 3) for l in range(n)) >= tolerance:
        radius += 2
    return radius


def dipole_strength(n):
    if n < 2:
        raise ValueError("An excited p state is required")
    return 256 * n**5 * (n - 1) ** (2 * n - 4) / (3 * (n + 1) ** (2 * n + 4))


def response_moments():
    """Exact ground-state dipole moments from radial integrals in atomic units."""

    def integral(power):
        return Fraction(factorial(power), 2 ** (power + 1))

    # b = 2 r² exp(-r), A b = 2 r exp(-r), A⁻¹ b = b (1+r/2)
    # for the reduced l=1 Hamiltonian A = H_1 - E_1s.
    return dict(
        dipole_norm=4 * integral(4),
        oscillator_sum=Fraction(8, 3) * integral(3),
        polarizability=Fraction(8, 3) * (integral(4) + integral(5) / 2),
    )


def additional_static_responses():
    def moment(power):
        return Fraction(factorial(power + 2), 2 ** (power + 1))

    return dict(
        scalar_r2=2 * (moment(4) + moment(5) / 3 - 3 * moment(2) - moment(3)),
        quadrupole=Fraction(2, 5) * (moment(4) / 2 + moment(5) / 3),
    )
