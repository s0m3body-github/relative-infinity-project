"""Hydrogen transition currents and their weak gravitational source in relative atomic units."""

from fractions import Fraction as F
from functools import cache
from math import comb, factorial
from typing import NamedTuple

from gravity.field_equations.hajduch import pi_bounds
from gravity.static_fields.finite_gravity import rational
from quantum.electron_current.hajduch_electron_current import phase

# Morel et al. (2020) recoil alpha. The remaining measured inputs use CODATA 2022.
ALPHA = 1 / F("137.035999206")
ME = F("9.1093837139e-31")
MP_OVER_ME = F("1836.152673426")
G = F("6.67430e-11")
C = 299792458
H = F("6.62607015e-34")
PI_LO, PI_HI = pi_bounds(10**32)
PI = (PI_LO + PI_HI) / 2
HBAR = H / (2 * PI)


def reduced_mass(mass_ratio):
    ratio = rational(mass_ratio)
    if ratio <= 0:
        raise ValueError("The positive constituent mass ratio is m_plus/m_minus.")
    return ME * ratio / (1 + ratio)


def gap(initial_n, final_n):
    if not 1 <= final_n < initial_n:
        raise ValueError("Emission needs a lower final principal quantum number.")
    return F(1, 2 * final_n**2) - F(1, 2 * initial_n**2)


@cache
def radial(level):
    """R(r) = sqrt(norm2) exp(-r/n) P(r), with r in reduced Bohr radii."""
    n, l = level
    if not (isinstance(n, int) and isinstance(l, int) and 0 <= l < n):
        raise ValueError("Use integer levels with 0 <= l < n.")
    degree = n - l - 1
    scale = F(2, n)
    norm2 = scale**3 * factorial(degree) / (2 * n * factorial(n + l))
    polynomial = [F(0)] * l
    for j in range(degree + 1):
        polynomial.append(
            (-1) ** j * comb(n + l, degree - j) * scale ** (l + j) / factorial(j)
        )
    return tuple(polynomial), norm2


def derivative(polynomial, n):
    """Differentiate the polynomial times its common exponential."""
    return tuple(
        (j + 1) * c_next - c / n
        for j, (c, c_next) in enumerate(zip(polynomial, polynomial[1:] + (0,)))
    )


def moment(left, right, radial_power, decay):
    """Finite polynomial integral using integral r^k exp(-decay*r) dr = k!/decay^(k+1)."""
    integral = F(0)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            if not a or not b:
                continue
            power = i + j + radial_power
            integral += a * b * factorial(power) / decay ** (power + 1)
    return integral


def radial_square(initial, final, power):
    pi, ni = radial(initial)
    pf, nf = radial(final)
    decay = F(1, initial[0]) + F(1, final[0])
    return ni * nf * moment(pf, pi, 2 + power, decay) ** 2


def virial_energies(level):
    n, l = level
    polynomial, norm2 = radial(level)
    decay = F(2, n)
    deriv = derivative(polynomial, n)
    kinetic = (
        norm2
        * (
            moment(deriv, deriv, 2, decay)
            + l * (l + 1) * moment(polynomial, polynomial, 0, decay)
        )
        / 2
    )
    potential = -norm2 * moment(polynomial, polynomial, 1, decay)
    return kinetic, potential


def dipole_coefficient(initial, final, form):
    """E1 partial rate in units of alpha^5 mu*c^2/hbar, summed over final polarizations."""
    ni, li = initial
    nf, lf = final
    pi, norm_i = radial(initial)
    pf, norm_f = radial(final)
    energy = gap(ni, nf)
    if form not in ("current", "length"):
        raise ValueError("Use current or length form.")
    if abs(li - lf) != 1:
        return F(0)
    angular = F(max(li, lf), 2 * li + 1)
    if form == "length":
        return F(4, 3) * angular * energy**3 * radial_square(initial, final, 1)
    decay = F(1, ni) + F(1, nf)
    angular_derivative = li + 1 if lf < li else -li
    velocity = moment(pf, derivative(pi, ni), 2, decay)
    velocity += angular_derivative * moment(pf, pi, 1, decay)
    return F(4, 3) * angular * energy * norm_i * norm_f * velocity**2


def decay_coefficient(level, form):
    radial(level)
    if form not in ("current", "length"):
        raise ValueError("Use current or length form.")
    n, l = level
    return sum(
        (
            dipole_coefficient(level, (nf, lf), form)
            for nf in range(1, n)
            for lf in (l - 1, l + 1)
            if 0 <= lf < nf
        ),
        F(0),
    )


def lifetime_ns(level, form):
    rate = (
        decay_coefficient(level, form)
        * reduced_mass(MP_OVER_ME)
        * C**2
        * ALPHA**5
        / HBAR
    )
    if not rate:
        raise ValueError(
            "This state has no electric-dipole decay in the approximation."
        )
    return 10**9 / rate


class Stress(NamedTuple):
    kinetic: F
    binding: F
    quadrupole: F


def transition_stress(initial_n, final_n):
    """d -> s STF amplitudes, in Hartrees divided by the common angular and radial normalizers."""
    pi, _ = radial((initial_n, 2))
    pf, _ = radial((final_n, 0))
    decay = F(1, initial_n) + F(1, final_n)
    energy = gap(initial_n, final_n)
    first = derivative(pf, final_n)
    second = derivative(first, final_n)
    kinetic = -moment(second, pi, 2, decay) + moment(first, pi, 1, decay)
    binding = -moment(pf, pi, 1, decay)
    quadrupole = -(energy**2) * moment(pf, pi, 4, decay) / 2
    return Stress(kinetic, binding, quadrupole)


def gravity_coefficient(initial_n, final_n):
    energy = gap(initial_n, final_n)
    radial2 = radial_square((initial_n, 2), (final_n, 0), 2)
    return F(4, 75) * energy**5 * radial2


def quadrupole_rates(initial_n, final_n, mass_ratio=MP_OVER_ME):
    """Conditional one-graviton and one-photon E2 partial rates in inverse seconds."""
    mu = reduced_mass(mass_ratio)
    ratio = rational(mass_ratio)
    charge_factor = (ratio - 1) / (ratio + 1)
    coefficient = gravity_coefficient(initial_n, final_n)
    gravity = coefficient * G * mu**3 * C * ALPHA**6 / HBAR**2
    electric = coefficient * mu * C**2 * ALPHA**7 * charge_factor**2 / (4 * HBAR)
    return gravity, electric


def mass_gap(initial_n, final_n):
    """Positive stationary upper-minus-lower rest-mass gap at Coulomb order, kg."""
    return reduced_mass(MP_OVER_ME) * ALPHA**2 * gap(initial_n, final_n)


def plasma_midpoint(x, y, half_step):
    """Cold neutral plasma, x proportional to drift speed and y to electric field."""
    x, y = rational(x), rational(y)
    cosine, sine = phase(rational(half_step))
    return cosine * x + sine * y, cosine * y - sine * x


def scalar_improvement(q):
    """q^mu q^nu - eta^(mu nu) q^2, in signature (-,+,+,+)."""
    time, *space = map(rational, q)
    if len(space) != 3:
        raise ValueError("Use one temporal and three spatial wavevector components.")
    vector = (time, *space)
    norm = sum(k**2 for k in space) - time**2
    metric = (-1, 1, 1, 1)
    return tuple(
        tuple(v * w - (metric[i] * norm if i == j else 0) for j, w in enumerate(vector))
        for i, v in enumerate(vector)
    )
