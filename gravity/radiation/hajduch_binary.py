"""Finite leading-quadrupole benchmark for the measured PSR B1913+16 decay."""
from fractions import Fraction as F
from math import ceil

from gravity.static_fields.finite_gravity import rational
from gravity.field_equations.hajduch import pi_bounds


def flux_moment(e):
    """Integrate the degree-four true-anomaly polynomial in six equally spaced phases."""
    e = rational(e)
    if not 0 <= e < 1:
        raise ValueError("Use an elliptic eccentricity in [0, 1).")
    total = F(0)
    for x in (1, F(1, 2), -F(1, 2), -1, -F(1, 2), F(1, 2)):
        speed_term = 12*(1 + 2*e*x + e*e) - 11*e*e*(1-x*x)
        total += (1+e*x)**2 * speed_term
    return total/72


def sixth_root_bounds(x, scale):
    x = rational(x)
    if x < 0 or not isinstance(scale, int) or scale < 1:
        raise ValueError("Use a nonnegative radicand and a positive integer precision.")
    target = x * scale**6
    left, right = 0, 1
    while right**6 < target:
        right *= 2
    while right-left > 1:
        mid = (left+right)//2
        if mid**6 <= target:
            left = mid
        else:
            right = mid
    if right**6 == target:
        return F(right, scale), F(right, scale)
    low = F(left, scale)
    if left**6 == target:
        return low, low
    return low, F(right, scale)


def period_change(period_days, eccentricity, m1, m2, tolerance):
    """Bound dimensionless dPb/dt at fixed inputs, using the paper's mass units."""
    days, e, m1, m2, tol = map(rational, (period_days, eccentricity, m1, m2, tolerance))
    if min(days, m1, m2, tol) <= 0 or not 0 <= e < 1:
        raise ValueError("Use positive period, masses and tolerance, and 0 <= e < 1.")
    solar_seconds = F("4.925490947e-6")
    # Raise |Pdot| to the sixth power so only one rational root needs enclosure.
    coefficient = ((F(192, 5)*m1*m2*flux_moment(e))**6
                   * (2*solar_seconds/(86400*days))**10
                   / ((m1+m2)**2 * (1-e*e)**21))
    scale = max(100, ceil(4/tol))
    while True:
        pl, ph = pi_bounds(scale)
        low = sixth_root_bounds(coefficient*pl**16, scale)[0]
        high = sixth_root_bounds(coefficient*ph**16, scale)[1]
        if high-low <= tol:
            return -high, -low
        scale *= 2


if __name__ == "__main__":
    e = F("0.6171340")
    assert flux_moment(0) == 1
    assert flux_moment(e) == 1+F(73, 24)*e**2+F(37, 96)*e**4
    assert sixth_root_bounds(F(1, 64), 100) == (F(1, 2), F(1, 2))
    lo, hi = period_change("0.322997448918", e, "1.438", "1.390", "1e-19")
    assert hi-lo <= F("1e-19")
    observed, galactic = F("-2.423e-12"), F("-0.025e-12")
    intrinsic, uncertainty = observed-galactic, F("0.004e-12")
    estimate = (lo+hi)/2
    print(f"Leading radiation prediction from rounded inputs: {float(estimate*10**12):.6f} x 10^-12")
    print(f"Timing fit: {float(observed*10**12):.3f} x 10^-12")
    print(f"Corrected measurement: {float(intrinsic*10**12):.3f} +/- "
          f"{float(uncertainty*10**12):.3f} x 10^-12")
    print(f"Observed minus predicted: {float((intrinsic-estimate)/uncertainty):+.2f} "
          "quoted observational standard errors")
