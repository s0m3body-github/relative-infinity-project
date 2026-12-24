"""Coherent orbital stress coupled through two inertial loads on a common exchange tick."""

from cmath import exp, phase
from fractions import Fraction
from itertools import product
from math import atan2, pi

from .. import records as binary
from . import material, records
from .structure.stellar import LEGACY_PAIR


def reflection(z1, z2):
    if min(z1, z2) <= 0:
        raise ValueError("Both characteristic impedances must be positive")
    a, b = Fraction(z1), Fraction(z2)
    return (a - b) / (a + b)


def delayed_share(z1, z2):
    return reflection(z1, z2) ** 2 / 4


def amplitude(period, m1, m2, t1, t2, share, harmonic=2):
    if min(period, m1, m2) <= 0 or min(t1, t2, harmonic) < 0 or not 0 <= share <= 1:
        raise ValueError(
            "Use a positive orbit and masses, causal times and a normalized share"
        )
    frequency = 2 * pi * harmonic / period
    delayed = (m2 * exp(-1j * frequency * t1) + m1 * exp(-1j * frequency * t2)) / (
        m1 + m2
    )
    return 1 + float(share) * (delayed - 1)


def transfer(period, m1, m2, t1, t2, *, harmonic=2):
    return amplitude(period, m1, m2, t1, t2, delayed_share(m1, m2), harmonic)


def circular(period, m1, m2, r1, r2, spin=0, *, stars=LEGACY_PAIR):
    """Masses and radii in solar units, period in seconds, derivatives in s/s."""
    if period <= 0 or not 0 <= spin <= 1 or min(r1, r2) < 0:
        raise ValueError(
            "Use a positive period, nonnegative radii and zero to synchronous feedback"
        )
    ec = records.eclipses
    first, second = stars
    t1 = first.time_scale() * material.kelvin_time(m1, r1 * material.SOLAR_RADIUS)
    t2 = second.time_scale() * material.kelvin_time(m2, r2 * material.SOLAR_RADIUS)
    spin_r1, spin_r2 = first.spin_radius(r1), second.spin_radius(r2)
    # Independent chirp formula with the same conservative spin feedback.
    total = m1 + m2
    axis = (ec.T_SUN * total * (period / (2 * pi)) ** 2) ** (1 / 3)
    feedback = (
        0.6
        * spin
        * total
        * material.SOLAR_RADIUS**2
        * (spin_r1**2 / m2 + spin_r2**2 / m1)
        / axis**2
    )
    if feedback >= 1:
        raise ValueError("The circular binding-energy slope must be positive")
    native = binary.relative_power() * ec.material_decay(
        period, m1, m2, spin_r1, spin_r2, spin
    )
    gr = (
        -(192 * pi / 5)
        * (2 * pi * ec.T_SUN / period) ** (5 / 3)
        * m1
        * m2
        / total ** (1 / 3)
        / (1 - feedback)
    )
    h = transfer(period, m1, m2, t1, t2)
    old = amplitude(period, m1, m2, t1, t2, 0.25)
    own_share = delayed_share(m1 * t2, m2 * t1) if min(t1, t2) > 0 else 0.25
    own = amplitude(period, m1, m2, t1, t2, own_share)
    compactness = ec.T_SUN * total / axis
    eta = m1 * m2 / total**2
    binding_slope = ec.T_SUN * total * eta * compactness * (1 - feedback) / 2
    luminosity = (32 / 5) * eta**2 * compactness**5
    outgoing = luminosity * binary.relative_power() * abs(h) ** 2
    return dict(
        masses=[m1, m2],
        radii=[r1, r2],
        spin=spin,
        period_s=period,
        times_s=[t1, t2],
        delayed_share=float(delayed_share(m1, m2)),
        power=abs(h) ** 2,
        old_power=abs(old) ** 2,
        directional=native,
        reference=gr,
        quarter=native * abs(old) ** 2,
        candidate=native * abs(h) ** 2,
        own_clock=native * abs(own) ** 2,
        phase_rad=phase(h),
        lag_s=-phase(h) * period / (4 * pi),
        energy_balance=dict(
            axis_light_seconds=axis,
            spin_feedback=feedback,
            binding_slope_G_over_c5_s=binding_slope,
            prompt_luminosity_G_over_c5=luminosity,
            candidate_luminosity_G_over_c5=outgoing,
            decay_from_work=-1.5 * period * outgoing / binding_slope,
        ),
    )


def share_range(a, b):
    """Enclose beta even when the two positive impedance intervals cross."""
    den_low, den_high = a[0] + b[1], a[1] + b[0]
    if min(den_low, den_high) == 0:
        return (0.0, 0.25)
    low = (a[0] - b[1]) / den_low
    high = (a[1] - b[0]) / den_high
    small = 0 if low <= 0 <= high else min(low**2, high**2)
    return max(0, small / 4 - 1e-14), min(0.25, max(low**2, high**2) / 4 + 1e-14)


def bounds(period, masses, radii, spin_max=0, *, stars=LEGACY_PAIR):
    """Outer ranges over a box. A passing calibration is checked separately."""
    a, b = masses
    ra, rb = radii
    if (
        period <= 0
        or min(a[0], b[0]) <= 0
        or min(ra[0], rb[0]) < 0
        or not 0 <= spin_max <= 1
        or any(lo > hi for lo, hi in (*masses, *radii))
    ):
        raise ValueError("Invalid period, spin or stellar interval")

    def times(m, r, star):
        return (
            star.time_scale()
            * material.kelvin_time(m[1], r[0] * material.SOLAR_RADIUS),
            star.time_scale()
            * material.kelvin_time(m[0], r[1] * material.SOLAR_RADIUS),
        )

    first, second = stars
    ta, tb = times(a, ra, first), times(b, rb, second)
    f = b[0] / (a[1] + b[0]), b[1] / (a[0] + b[1])
    share = share_range(a, b)
    own = share_range((a[0] * tb[0], a[1] * tb[1]), (b[0] * ta[0], b[1] * ta[1]))
    axis_min = (material.SOLAR_TIME * (a[0] + b[0]) * (period / (2 * pi)) ** 2) ** (
        1 / 3
    )
    feedback_max = (
        0.6
        * spin_max
        * (a[1] + b[1])
        * material.SOLAR_RADIUS**2
        * (first.spin_radius(ra[1]) ** 2 / b[0] + second.spin_radius(rb[1]) ** 2 / a[0])
        / axis_min**2
    )
    if feedback_max >= 1:
        raise ValueError(
            "Spin feedback exceeds the domain of the orbital energy balance"
        )
    ec = records.eclipses
    prompt = (
        ec.material_decay(period, a[1], b[1]) * (1 + 1e-12) / (1 - feedback_max),
        ec.material_decay(period, a[0], b[0]) * (1 - 1e-12),
    )

    def decay(betas):
        # |1 + beta*(B-1)|² is decreasing up to beta=1/2 for |B| <= 1.
        upper = material.circular_box(period, ta, tb, f, betas[0])[1]
        lower = material.circular_box(period, ta, tb, f, betas[1])[0]
        return prompt[0] * min(1, upper + 1e-12), prompt[1] * max(0, lower - 1e-12)

    def sine(t):
        low, high = material.loss_range(
            (0.25 - 2 * t[1] / period, 0.25 - 2 * t[0] / period)
        )
        return 1 - 2 * high, 1 - 2 * low

    imag = [
        v * (w * x + (1 - w) * y)
        for v, w, x, y in product(share, f, sine(ta), sine(tb))
    ]
    angles = [
        atan2(-y, x) for y, x in product((min(imag), max(imag)), (1 - 2 * share[1], 1))
    ]
    return dict(
        candidate=decay(share),
        reference=prompt,
        own_clock=decay(own),
        quarter=decay((0.25, 0.25)),
        phase_rad=(min(angles) - 1e-12, max(angles) + 1e-12),
        delayed_share=share,
        own_clock_share=own,
    )
