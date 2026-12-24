"""Finite rational bounds on Schwarzschild periapsis advance in turns per orbit."""
from fractions import Fraction
from math import ceil, comb, floor

from gravity.static_fields.finite_gravity import rational


def advance_turns(p, eccentricity, tolerance):
    """Use turning radii p/(1±e) in mass lengths. At e=0 return the circular limit."""
    p, e, tolerance = map(rational, (p, eccentricity, tolerance))
    if not 0 <= e < 1 or p <= 6 + 2*e or tolerance <= 0:
        raise ValueError("Require 0 <= e < 1, p > 6 + 2e and a positive tolerance.")
    q = (6 + 2*e)/p
    n = 0
    lower = Fraction(0)
    tail = q/(1-q)
    while tail > tolerance:
        n += 1
        # Constant Laurent coefficient of (6 + e*z + e/z)^n, its angular mean.
        moment = sum(comb(n, 2*j) * comb(2*j, j) * 6**(n-2*j) * e**(2*j)
                     for j in range(n//2 + 1))
        lower += Fraction(comb(2*n, n), 4**n) * moment / p**n
        tail *= q
    return lower, lower + tail, n


def s2_semilatus(mass_solar, distance_kpc, axis_mas, e):
    """Convert angular orbital elements to a representative p in mass lengths."""
    mass_length_m = mass_solar * Fraction("1.3271244e20") / 299792458**2
    return axis_mas * distance_kpc * 149597870700 * (1-e**2) / mass_length_m


if __name__ == "__main__":
    # For p=8 the circular-limit answer is (1 - 6/8)^(-1/2) - 1 = 1 turn.
    lo, hi, _ = advance_turns(8, 0, "1e-6")
    assert lo <= 1 <= hi and hi-lo <= Fraction("1e-6")
    # Through order two, the average of (6 + 2e*cos(chi))² is 36 + 2e².
    lo, _, order = advance_turns(100, "0.5", "0.001")
    assert order == 2 and lo == Fraction(3, 100) + Fraction(3, 8)*Fraction("36.5")/100**2

    # GRAVITY 2020 Table E.1 central values, with a in mas, D in kpc.
    mass, distance, axis, e = map(Fraction, ("4.261e6", "8.2467", "125.058", "0.884649"))
    p = s2_semilatus(mass, distance, axis, e)
    arcmin_per_turn = 21600
    tolerance = Fraction("0.001")/arcmin_per_turn
    lo, hi, order = advance_turns(p, e, tolerance)
    assert hi-lo <= tolerance and 12 < lo*arcmin_per_turn < hi*arcmin_per_turn < 13
    print(f"S2 illustrative turning-point inputs: p={float(p):.3f}, e={e}")
    print(f"GR leading advance: {float(3*arcmin_per_turn/p):.6f} arcmin/orbit")
    # Round endpoints outwards for the displayed interval as well.
    scale = 10**6
    low_units = floor(lo*arcmin_per_turn*scale)
    high_units = ceil(hi*arcmin_per_turn*scale)
    print(f"Order {order} advance: [{low_units/scale:.6f}, {high_units/scale:.6f}] arcmin/orbit")

    # Vary the four inputs over the published marginal fit errors as a box.
    dm, dd, da, de = map(Fraction, ("0.012e6", "0.0093", "0.041", "0.000066"))
    max_p = s2_semilatus(mass-dm, distance+dd, axis+da, e-de)
    min_p = s2_semilatus(mass+dm, distance-dd, axis-da, e+de)
    box_lo, _, _ = advance_turns(max_p, e-de, tolerance)
    _, box_hi, _ = advance_turns(min_p, e+de, tolerance)
    assert box_lo < lo <= hi < box_hi
    print("Advance over the input box (arcmin/orbit): "
          f"[{floor(box_lo*arcmin_per_turn*1000)/1000:.3f}, "
          f"{ceil(box_hi*arcmin_per_turn*1000)/1000:.3f}]")
