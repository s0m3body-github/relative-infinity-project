"""Spin-odd drift from closed light paths around a weak, stationary rotating sphere."""
from fractions import Fraction as F
from math import ceil, floor

from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.orbits.finite_free_fall import atan_small, cost
from gravity.static_fields.finite_gravity import rational


def shell_current_moment(shell_radius, observer_radius):
    """Mean of cos(theta)/distance for a uniform shell, by exact quadratic quadrature."""
    a, r = map(rational, (shell_radius, observer_radius))
    if not 0 < a < r:
        raise ValueError("The observation point must be exterior to the shell.")

    def integrand(distance):
        return (r*r + a*a - distance**2)/(4*r*r*a*a)

    return (2*a)/6 * (integrand(r-a) + 4*integrand(r) + integrand(r+a))


def axial_loop_curl(x, z, half_side, scale):
    """Closed square in the xy plane, for H = (−y,x,0)/|position|³, unit spin."""
    x, z, h = map(rational, (x, z, half_side))
    if h <= 0 or scale < 1 or not isinstance(scale, int):
        raise ValueError("Use a positive loop size and integer precision.")
    corners = [(x-h, -h), (x+h, -h), (x+h, h), (x-h, h)]
    low = high = F(0)
    for (x0, y0), (x1, y1) in zip(corners, corners[1:] + corners[:1]):
        xm, ym = (x0+x1)/2, (y0+y1)/2
        r2 = xm*xm + ym*ym + z*z
        if not r2:
            raise ValueError("The dipole is singular at the source.")
        inv_lo, inv_hi = root_bounds(1/r2**3, scale)
        weight = xm*(y1-y0) - ym*(x1-x0)
        ends = (weight*inv_lo, weight*inv_hi)
        low += min(ends)
        high += max(ends)
    return low/(4*h*h), high/(4*h*h)


def cos_bounds(x, scale):
    """Alternating cosine bounds for a nonnegative angle below pi/2."""
    value = term = F(1)
    n = 0
    while True:
        n += 1
        term *= -x*x/((2*n-1)*(2*n))
        if abs(term)*scale <= 1:
            return min(value, value+term), max(value, value+term)
        value += term


def projected_drift(spin, radius, declination_deg, tolerance):
    """Bound signed west-axis drift in mas per Julian year, for the circular polar model."""
    spin, r, dec, tol = map(rational, (spin, radius, declination_deg, tolerance))
    if r <= 0 or abs(dec) >= 90 or tol <= 0:
        raise ValueError("Require r > 0, |declination| < 90 degrees and positive tolerance.")
    # Each spherical shell with this J gives the same exterior strength.
    a = r/2
    dipole = 4 * F(3, 2) * shell_current_moment(a, r)/a
    g, c = F("6.67430e-11"), 299792458
    seconds_per_year = 31557600
    amplitude = g*abs(spin)*dipole/(2*c*c*r) * seconds_per_year * (180*3600000)
    h = F(1, 16)  # all diagnostic squares exterior to Earth for the GP-B orbit
    while True:
        scale = max(10**12, ceil(1/tol)) * h.denominator**2
        at5, at239 = atan_small(F(1, 5), scale), atan_small(F(1, 239), scale)
        pi_lo, pi_hi = 16*at5[0]-4*at239[1], 16*at5[1]-4*at239[0]
        proj_lo = max(0, cos_bounds(pi_hi*abs(dec)/180, scale)[0])
        proj_hi = cos_bounds(pi_lo*abs(dec)/180, scale)[1]
        pole = axial_loop_curl(0, 1, h, scale)
        equator = axial_loop_curl(1, 0, h, scale)
        # The finite mean increases to 1/2 upon spatial refinement.
        mean_lo = (pole[0]+equator[0])/2
        low = amplitude*max(0, mean_lo)*proj_lo/pi_hi
        high = amplitude*F(1, 2)*proj_hi/pi_lo
        if high-low <= tol:
            if spin > 0:
                return -high, -low, h
            return low, high, h
        h /= 2


if __name__ == "__main__":
    # Check the signed moving-link cost by transforming forward/backward light slopes.
    u, beta = F(1, 10000), F(1, 1000)
    index = cost(u)**2
    forward = (index+beta)/(1+index*beta)
    backward = (index-beta)/(1-index*beta)
    assert backward-forward == 2*beta*(index**2-1)/(1-(index*beta)**2)
    for a in (F(1, 10), F(1, 2), F(9, 10)):
        assert shell_current_moment(a, 1) == a/3

    h = F(9, 40)  # sqrt(1+h²) = 41/40
    t = F(40, 41)**3
    for x, z, expected in ((0, 1, 2*t), (1, 0, t - 2/(1-h*h)**2)):
        lo, hi = axial_loop_curl(x, z, h, 10**20)
        assert lo <= expected <= hi and hi-lo < F("1e-17")

    earth_spin = F("5.86029e33")  # kg m²/s, geodetic EGM2008 zero-tide value
    radius = 7018000  # m, rounded in-flight GPS mean semimajor axis (Li et al., Fig. 4)
    declination = F("16.84126106")
    tol = F("0.001")
    lo, hi, h = projected_drift(earth_spin, radius, declination, tol)
    assert hi-lo <= tol and hi < 0
    assert projected_drift(-earth_spin, radius, declination, tol)[:2] == (-hi, -lo)
    assert projected_drift(0, radius, declination, tol)[:2] == (0, 0)
    # Exact r^-3 scaling at the same angular mesh and proportionate tolerance.
    assert projected_drift(earth_spin, 2*radius, declination, tol/8)[:2] == (lo/8, hi/8)
    print(f"Loop half-side / orbital radius: {h}")
    print(f"West-axis drift [{floor(10000*lo)/10000:.4f}, "
          f"{ceil(10000*hi)/10000:.4f}] mas/Julian year")
    # Conservative reading of the science-phase semimajor axes on the GPS plot.
    range_lo = projected_drift(earth_spin, 7017900, declination, tol)[0]
    range_hi = projected_drift(earth_spin, 7018200, declination, tol)[1]
    assert range_lo <= lo <= hi <= range_hi
    print(f"Over the in-flight radius range [{floor(1000*range_lo)/1000:.3f}, "
          f"{ceil(1000*range_hi)/1000:.3f}] mas/Julian year")
    observed, uncertainty = F("-37.2"), F("7.2")
    residual = (observed - (lo+hi)/2)/uncertainty
    print(f"Published measurement {float(observed):.1f} +/- {float(uncertainty):.1f} mas/yr")
    print(f"Observed minus predicted, in quoted standard errors: {float(residual):+.3f}")
