"""Leading magnetic response to a central potential, with finite rational log enclosures."""

from fractions import Fraction as F
from functools import lru_cache
from math import factorial

from foundations.finite_math.relative_infinity_toolkit_v02 import log_interval
from gravity.static_fields.finite_gravity import rational as as_rational
from ..hydrogen_continuum.records import ION_HZ
from ..rydberg_transport.response import blind_tests
from ..seasonal_ionization.records import HF_KHZ
from .response import blind_extension, gain


def scaled(interval, coefficient):
    a, b = interval
    return tuple(sorted((coefficient * a, coefficient * b)))


def polynomial(coefficients, k):
    return sum(c * k**i for i, c in enumerate(coefficients))


@lru_cache
def spin_kernel(level, b):
    """Fractional derivative of S contact density or of <r^-3> for 2P, per reduced Hartree."""
    b = as_rational(b)
    if level not in ((1, 0), (2, 0), (2, 1)) or b <= 0:
        raise ValueError("This kernel covers 1S, 2S and 2P for a decaying exponential")
    n, ell = level
    a, p = 2 * ell + 1, n - ell - 1
    t = n * F(b) / 2
    s, q = 1 + t, t / (1 + t)
    g0, g1 = -(a + 1) / s, 1 / (s * t)
    power = [-g0, -g1]
    if p == 1:
        h0, h1 = (a + 1) / s**2, 1 / s**2 - 1 / t**2
        power = [
            -(a + 1) * g0 - g0 * g0 - h0,
            -(a + 1) * g1 - 2 * g0 * g1 - h1,
            -g1 * g1,
        ]
    power = [c * n / (2 * s ** (a + 1)) for c in power]

    # J_kp(b)/N_k = q^k M(k). The excluded k=p row gives first-order work.
    def overlap(k):
        return q**k * polynomial(power, k)

    w = overlap(p) / n**2

    def zero_range(k):
        return F(n, 2) * (
            (2 * p + a + 1) * (k == p) - (p + 1) * (k == p + 1) - (p + a) * (k == p - 1)
        )

    def coefficient(k):
        return -n * (overlap(k) - w * zero_range(k)) / (k - p)

    def norm(k):
        return factorial(k + a) // factorial(k)

    adjacent = [k for k in (p - 1, p + 1) if k >= 0]
    dp = -sum(coefficient(k) * zero_range(k) * norm(k) for k in adjacent) / (
        n**2 * norm(p)
    )

    # Divide (k+1) M(k) by k-p and sum the resulting geometric moments exactly.
    numerator = [x + y for x, y in zip(power + [0], [0] + power, strict=True)]
    quotient = [F(0)] * len(power)
    for i in range(len(power), 0, -1):
        quotient[i - 1] = numerator[i]
        numerator[i - 1] += p * numerator[i]
    remainder = numerator[0]
    moments = [1 / (1 - q), q / (1 - q) ** 2, q * (1 + q) / (1 - q) ** 3]
    divided = sum(
        c * m for c, m in zip(quotient, moments[: len(quotient)], strict=True)
    )
    divided -= q**p * polynomial(quotient, p)
    divided += remainder * sum(q**k / (k - p) for k in range(p))
    normalization = (p + 1) * dp + n * w * sum(
        (k + 1) * zero_range(k) / (k - p) for k in adjacent
    )
    rational = 2 * (normalization - n * divided) / (p + 1)
    log_weight = -F(2 * n, p + 1) * remainder * q**p
    bounds = log_interval(s, F(1, 10**28))
    lo, hi = scaled((bounds["low"], bounds["high"]), log_weight)
    return rational + lo, rational + hi


def profile_spin(profile, level):
    intervals = [
        scaled(spin_kernel(level, b), c)
        for b, c in zip(profile["inverse_ranges"], profile["weights"], strict=True)
    ]
    return tuple(map(sum, zip(*intervals, strict=True)))


def spin_gain(profile, two_p_hz=59_220_000):
    s, p = (profile_spin(profile, level) for level in ((2, 0), (2, 1)))
    denominator = -4 * ION_HZ * profile["threshold"]
    a, b = scaled(s, 3 * HF_KHZ * 1000 / denominator), scaled(p, two_p_hz / denominator)
    return tuple(gain(profile) + x + y for x, y in zip(a, b, strict=True))


@lru_cache
def spin_gains():
    six, seven = blind_tests()[1], blind_extension()
    a, b = spin_gain(six), spin_gain(seven)
    assert a[0] > 0
    ratios = [v / w for v in b for w in a]
    # Subtract from the seven-term potential a multiple of the six-term potential
    # to cancel its full magnetic-plus-orbital gap. Both preserve the older clocks.
    retained = (1 - max(ratios), 1 - min(ratios))

    def mid(x):
        return float(sum(x) / 2)

    def display_enclosure(interval):
        from math import ceil, floor

        scale = 10**12
        return [floor(interval[0] * scale) / scale, ceil(interval[1] * scale) / scale]

    return {
        "six_total": display_enclosure(a),
        "seven_total": display_enclosure(b),
        "retained_threshold_fraction": display_enclosure(retained),
        "six_contact_2s": mid(profile_spin(six, (2, 0))),
        "six_inverse_cube_2p": mid(profile_spin(six, (2, 1))),
        "six_total_with_2p_input_one_se": [
            mid(spin_gain(six, f)) for f in (59_080_000, 59_360_000)
        ],
    }
