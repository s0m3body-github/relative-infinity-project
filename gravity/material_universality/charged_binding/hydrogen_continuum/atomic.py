"""Finite energy-normalized 1s to free-p dipole moment and its Coulomb reference."""

from fractions import Fraction as F
from functools import lru_cache
from math import atan, ceil, exp, expm1, floor, pi, sqrt

from foundations.finite_math.relative_infinity_toolkit_v02 import exp_interval
from gravity.quantum_exchange.hydrogen_source.atom import (
    ALPHA,
    MP_OVER_ME,
    PI_HI,
    PI_LO,
    C,
    H,
    reduced_mass,
)
from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational

MU = reduced_mass(MP_OVER_ME)
MB_PER_M2 = 10**22


def moment_interval(k2, tolerance):
    """Enclose all further integrated Taylor sums by contracting pairs of terms."""
    s, tolerance = rational(k2), rational(tolerance)
    if not 0 <= s < 1 or tolerance <= 0:
        raise ValueError("Require 0 <= k² < 1 and positive tolerance.")
    old, last = F(24), F(-60)
    total = old + last
    m = 2
    while True:
        a = F(2 * (m + 4), m * (m + 3))
        b = s * F(m + 4, m)
        q = a + b
        if q < 1:
            tail = 2 * max(abs(old), abs(last)) * q / (1 - q)
            if 2 * tail <= tolerance:
                return total - tail, total + tail, m - 1
        old, last = last, -a * last - b * old
        total += last
        m += 1


def rounded(low, high, scale):
    return F(floor(low * scale), scale), F(ceil(high * scale), scale)


def coulomb_exponential(s):
    """Enclose exp(-2π/k) using a bounded argument and outward-rounded squaring."""
    if s == 0:
        return F(0), F(0)
    k_lo, k_hi = root_bounds(s, 10**18)
    if 2 * PI_LO / k_hi >= 64:
        return F(0), F(1, 2**64)
    x_lo, x_hi = rounded(2 * PI_LO / k_hi, 2 * PI_HI / k_lo, 10**15)
    low = exp_interval(-x_hi / 64, F(1, 10**20))["low"]
    high = exp_interval(-x_lo / 64, F(1, 10**20))["high"]
    for _ in range(6):
        low, high = rounded(low**2, high**2, 10**20)
    return low, high


@lru_cache(maxsize=64)
def cross_section(k2):
    """Return lower and upper photoionization cross sections in Mb and last order."""
    s = rational(k2)
    lo, hi, order = moment_interval(s, F(1, 10**11))
    z_lo, z_hi = coulomb_exponential(s)
    factor = F(8, 27) * (H / (MU * C)) ** 2 * (1 + s) ** 2 * MB_PER_M2 / ALPHA
    sq_lo = min(lo**2, hi**2) if lo * hi > 0 else 0
    bounds = rounded(factor * sq_lo / (1 - z_lo), factor * max(lo**2, hi**2) / (1 - z_hi), 10**10)
    return *bounds, order


def stobbe(k2):
    """Independent closed nonrelativistic 1s absorption cross section, in Mb."""
    s = float(k2)
    if s < 0:
        raise ValueError("A free final electron requires k² >= 0.")
    k = sqrt(s)
    shape = exp(-4 * atan(k) / k) / -expm1(-2 * pi / k) if k else exp(-4)
    bohr = float(H / (MU * C * ALPHA)) / (2 * pi)
    return 512 * pi * pi / 3 * float(ALPHA) * bohr**2 * MB_PER_M2 * shape / (1 + s) ** 4
