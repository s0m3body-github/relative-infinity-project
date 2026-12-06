"""Finite fine- and hyperfine-state evolution followed by dipole emission at right angles."""

from cmath import exp as complex_exp
from functools import cache
from itertools import product
from math import expm1, fsum, pi, sqrt


def _spin_half(j2, m2, spin, coupled2):
    """Condon–Shortley coupling of j,m to one spin 1/2, in doubled angular units."""
    if abs(m2) > j2 or abs(m2 + spin) > coupled2:
        return 0.0
    if coupled2 == j2 + 1:
        return sqrt((j2 + spin * m2 + 2) / (2 * (j2 + 1)))
    if coupled2 == j2 - 1:
        return -spin * sqrt((j2 - spin * m2) / (2 * (j2 + 1)))
    return 0.0


@cache
def retention(
    lifetime_ns=1.596, fine_MHz=10969.0, hyper_MHz=(59.2, 23.65), gate_lifetimes=24.0
):
    """Surviving rank-two alignment of an initially unpolarized-spin 2p atom."""
    if lifetime_ns < 0:
        raise ValueError("Lifetime must be nonnegative")
    if gate_lifetimes is not None and gate_lifetimes <= 0:
        raise ValueError("Positive integration window required")
    states = [(m, s, i) for m, s, i in product((-1, 0, 1), (-1, 1), (-1, 1))]
    components = []
    for j2, interval, center in ((1, hyper_MHz[0], 0.0), (3, hyper_MHz[1], fine_MHz)):
        for f2 in (j2 - 1, j2 + 1):
            # Preserve the degeneracy-weighted fine-structure centroid.
            shift = (
                j2 / (2 * (j2 + 1)) if f2 == j2 + 1 else -(j2 + 2) / (2 * (j2 + 1))
            ) * interval
            for mf2 in range(-f2, f2 + 1, 2):
                vec = [
                    (
                        _spin_half(2, 2 * m, s, j2) * _spin_half(j2, 2 * m + s, i, f2)
                        if 2 * m + s + i == mf2
                        else 0.0
                    )
                    for m, s, i in states
                ]
                components.append((center + shift, vec))
    # Start with m=0 and trace over both initially unpolarized spins at emission.
    zero = [i for i, (m, _, _) in enumerate(states) if m == 0]
    p0 = 0.0
    for a, u in components:
        for b, v in components:
            overlap = fsum(u[i] * v[i] for i in zero)
            z = 2 * pi * 1e-3 * lifetime_ns * (a - b)
            if gate_lifetimes is None:
                weight = 1 / (1 + z * z)
            elif z == 0.0:
                weight = 1.0
            else:
                rate = complex(1, -z)
                # The finite exponential average of cos(z t), with time in lifetimes.
                # Use a series at tiny gates where direct exponential subtraction loses precision.
                argument = rate * gate_lifetimes
                if abs(argument) < 1.0e-5:
                    numerator = argument * (
                        1 - argument / 2 + argument**2 / 6 - argument**3 / 24
                    )
                else:
                    numerator = 1 - complex_exp(-argument)
                weight = (numerator / rate).real / (-expm1(-gate_lifetimes))
            p0 += overlap**2 * weight / 4
    return (3 * p0 - 1) / 2


def direct(zero, one, alignment):
    """Polarization and isotropic-equivalent cross section of prompt photons seen at 90°."""
    total = zero + 2 * one
    if min(zero, one) < 0 or total <= 0:
        raise ValueError("Positive magnetic population required")
    difference = alignment * (zero - one)
    side = total + difference / 2
    return 1.5 * difference / side, side


def prompt_parts(direct_side, cascade_fraction):
    if not 0 <= cascade_fraction < 1:
        raise ValueError("Invalid fraction of the detected prompt signal")
    return direct_side, direct_side * cascade_fraction / (1 - cascade_fraction)


def count_ratio(quench_integral, prompt_side, quench_polarization):
    return quench_integral / ((1 - quench_polarization / 3) * prompt_side)
