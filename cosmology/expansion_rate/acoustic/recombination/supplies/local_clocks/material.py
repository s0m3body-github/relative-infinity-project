"""Finite local response of a canonical scalar coupled to electron rest mass."""

from fractions import Fraction as F

from gravity.material_universality.charged_binding.constants import ELECTRON_U as ME_U

C = 299792458
GM_SUN = 132712440000000000000
GM_EARTH = 398600400000000
R_SUN = 695700000
R_EARTH = 6371000
AU = 149597870700
EARTH_ELECTRONS = F(".4870") * ME_U
D = 16


def born_error(local, maximum, order):
    """Remainder after order applications of the outgoing Helmholtz kernel."""
    if not 0 <= local <= maximum < 1 or order < 1:
        raise ValueError(
            "A convergent positive kernel bound and positive order are required."
        )
    return local * maximum**order / (1 - maximum)


def clock_rate(d, x, velocity, gain):
    return -d * gain**2 * x * velocity / (1 + d * gain**2 * x * x / 2)


def solar_amplitude(d, x, peri, aph):
    """Half the relative peak difference, positive for a faster optical/Cs ratio at perihelion."""
    u = d * x * x / 2
    return u * (aph - peri) * (aph + peri) / (2 + u * (peri * peri + aph * aph))


def scattering(sun, peri, aph, d=D):
    """Static incident mode, Sun and Earth; outward bounds in the stated density model."""
    kernel = 2 * d * F(GM_SUN, C * C) * ME_U
    earth = 2 * d * F(GM_EARTH, C * C * R_EARTH) * EARTH_ELECTRONS
    # Spherical Earth, density everywhere below three times its mean. Absolute
    # charge bound permits one electron per u throughout the density sphere.
    supremum = (
        kernel * F(sun["center_upper"]) / R_SUN
        + 9 * d * F(GM_EARTH, C * C * R_EARTH) * ME_U
    )

    def gains(distance):
        lo = earth + kernel * F(sun["electrons_lo"]) / (distance * AU + R_EARTH)
        hi = earth + kernel * F(sun["electrons_hi"]) / (distance * AU - R_EARTH)
        mid = (
            1
            - earth
            - kernel
            * (F(sun["electrons_lo"]) + F(sun["electrons_hi"]))
            / (2 * distance * AU)
        )
        # For a static constant incident field 0<F<=1, hence the first
        # scattering term always overestimates the deficit.
        return 1 - hi, mid, 1 - lo + born_error(hi, supremum, 1)

    return supremum, gains(peri), gains(aph)


def fall_coefficients(d, source, ti, pt):
    """Bare electron mass fractions relative to each body's mass at zero field."""
    a = source + ti + pt + 2 * d * source * (ti + pt)
    b = source * (ti + pt) + ti * pt + 4 * d * source * ti * pt
    c = source * ti * pt
    return 4 * d * source * (ti - pt), a, b, c


def fall_ratio(u, d, source, ti, pt):
    k, a, b, c = fall_coefficients(d, source, ti, pt)
    return k * u / (1 + u * (a + u * (b + c * u)))


def force_per_clock(u, d, source, ti, pt):
    """d eta / d ln(optical/Cs) in the point-body weak-force law."""
    k, a, b, c = fall_coefficients(d, source, ti, pt)
    return (
        -k
        * (1 + u)
        * (1 - b * u * u - 2 * c * u**3)
        / (1 + u * (a + u * (b + c * u))) ** 2
    )


def excess_from_fall(eta, d, source, ti, pt, tolerance):
    """Bisection with an enclosed root on the monotone 0<=u<=1 branch."""
    k, _, b, c = fall_coefficients(d, source, ti, pt)
    if (
        k <= 0
        or b + 2 * c >= 1
        or not 0 <= eta <= fall_ratio(1, d, source, ti, pt)
        or tolerance <= 0
    ):
        raise ValueError(
            "The chosen force measurement must have a root on the monotone branch."
        )
    lo, hi = F(0), F(1)
    while hi - lo > tolerance:
        mid = (lo + hi) / 2
        if fall_ratio(mid, d, source, ti, pt) < eta:
            lo = mid
        else:
            hi = mid
    return lo, hi
