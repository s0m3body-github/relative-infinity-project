"""Compare local pulse and radial echo records at matched circumferences, GM/c² = 1."""
from fractions import Fraction
from math import isqrt

from gravity.static_fields.finite_gravity import radial_protocol, rational
from foundations.finite_math.relative_infinity_toolkit_v02 import log_interval


def root_bounds(value, scale):
    scaled = value * scale**2
    lower = Fraction(isqrt(scaled.numerator // scaled.denominator), scale)
    upper = lower if lower**2 == value else lower + Fraction(1, scale)
    return lower, upper


def cube_root_bounds(a, scale):
    # Integer bisection halves a finite bracket, including exact endpoint roots.
    n = a * scale**3
    lo, hi = 0, (a + 1) * scale
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**3 <= n:
            lo = mid
        else:
            hi = mid
    return Fraction(lo, scale), Fraction(lo if lo**3 == n else hi, scale)


def compare(inner, outer, cells=4096):
    """Bound fractional differences for this uniform mesh and every refinement."""
    a, b = rational(inner), rational(outer)
    if not (0 < a < b and a*a > Fraction(1, 2)):
        raise ValueError("Use outward-increasing circumferences on the exterior branch.")
    if not isinstance(cells, int) or cells < 1:
        raise ValueError("Supply a positive integer number of shells.")
    # Isolated source: the outer boundary has the field of the enclosed unit mass.
    net = radial_protocol([a, b], 1, 1, outer_potential=1/b)
    u, v = net["potential"]
    sa, sb = (1 + x + x*x/2 for x in (u, v))
    ra, rb = a*sa, b*sb
    fa, fb = 1 - 2/ra, 1 - 2/rb
    pulse_squared = net["frequency_ratio"]**2 * fb/fa
    assert pulse_squared == (1 + v**4/4)/(1 + u**4/4)
    scale = 10**24 * cells**2
    pulse = tuple(x - 1 for x in root_bounds(pulse_squared, scale))

    # Radial Schwarzschild light travel multiplied by the emitter's clock factor.
    lapse = root_bounds(fa, scale)
    logarithm = log_interval((rb-2)/(ra-2), Fraction(1, scale))
    gr_low = 2*lapse[0]*(rb-ra + 2*logarithm["low"])
    gr_high = 2*lapse[1]*(rb-ra + 2*logarithm["high"])

    # Every finite refinement lies above the integral of the convex optical cost.
    # The composite trapezoid error per unit length is at most h² max(f'')/12.
    log_span = log_interval(b/a, Fraction(1, scale))
    polynomial = b-a + 2*(u-v) + (u**2-v**2)/2 + (u**3-v**3)/12
    refined_low = 2*(polynomial + 2*log_span["low"])/sa
    refined_high = 2*(polynomial + 2*log_span["high"])/sa
    max_curvature = 4*u**3 + 12*u**4 + 12*u**5 + 5*u**6
    spacing = (b-a)/cells
    error = 2*(b-a)*spacing**2*max_curvature/(12*sa)
    echo = refined_low/gr_high - 1, (refined_high + error)/gr_low - 1
    return pulse, echo


if __name__ == "__main__":
    # Check the enclosure against direct graph solutions at multiple resolutions.
    for cells in (1, 4, 16):
        a, b = Fraction(2), Fraction(4)
        radii = [a + (b-a)*i/cells for i in range(cells + 1)]
        exact = radial_protocol(radii, 1, 1, outer_potential=1/b)["echo_phase"]
        # Independent GR calculation for the worked example: F_A = 5/13,
        # R_B - R_A = 15/8, (R_B - 2)/(R_A - 2) = 5/2.
        root = root_bounds(Fraction(5, 13), 10**24)
        log = log_interval(Fraction(5, 2), Fraction(1, 10**24))
        gr_min = 2*root[0]*(Fraction(15, 8) + 2*log["low"])
        gr_max = 2*root[1]*(Fraction(15, 8) + 2*log["high"])
        _, (lo, hi) = compare(a, b, cells)
        assert lo <= exact/gr_max - 1 <= exact/gr_min - 1 <= hi

    print("u_inner   pulse difference (%)       radial echo difference (%)")
    for inner in (100, 10, 2):
        pulse, echo = compare(inner, 2*inner)
        assert pulse[0] <= pulse[1] < 0 < echo[0] <= echo[1]
        assert echo[1] - echo[0] < Fraction(1, 10**7)
        print(f"{1/inner:7.2f}   {float(100*pulse[0]):+.9g}             "
              f"[{float(100*echo[0]):+.10g}, {float(100*echo[1]):+.10g}]")

    # Scale of the 33 cm clock experiment for an isolated spherical Earth.
    shift = Fraction("9.80") * Fraction("0.33") / 299792458**2
    earth_potential = Fraction("7e-10")
    separation = earth_potential**3 * shift / 2
    print(f"Raised clock, shared leading shift: {float(shift):+.3g}")
    print(f"Estimated magnitude of model separation: {float(separation):.2g}")
