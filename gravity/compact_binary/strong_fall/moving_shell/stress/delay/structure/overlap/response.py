"""A reciprocal quadrupole port and bounds from its static compliance."""

from cmath import exp
from math import cos, fsum, isfinite, pi, sqrt


def burkart_weight(q, frequency_ratio, inertia):
    """Convert the energy convention in Burkart et al. B5/B22 to squared mass overlap."""
    if (
        not all(map(isfinite, (q, frequency_ratio, inertia)))
        or min(frequency_ratio, inertia) <= 0
    ):
        raise ValueError("Use finite overlap and positive frequency and inertia")
    return 2 * (frequency_ratio * q) ** 2 / (15 * inertia / (4 * pi))


def port(angular_frequency, times, weights):
    if (
        len(times) != len(weights)
        or len(weights) == 0
        or not isfinite(angular_frequency)
    ):
        raise ValueError("Give each return a weight and use a finite frequency")
    if (
        any(not isfinite(x) or x < 0 for x in (*times, *weights))
        or abs(fsum(weights) - 1) > 2e-11
    ):
        raise ValueError("The reciprocal port has positive returns of total weight one")
    terms = [
        w * exp(-1j * angular_frequency * t)
        for t, w in zip(times, weights, strict=True)
    ]
    return complex(fsum(v.real for v in terms), fsum(v.imag for v in terms))


def rms_time(dynamical_time, inertia, apsidal):
    """Exact second moment for a stable, complete adiabatic quadrupole spectrum."""
    if not all(isfinite(x) and x > 0 for x in (dynamical_time, inertia, apsidal)):
        raise ValueError(
            "Use a positive dynamical time, moment of inertia and apsidal constant"
        )
    return 2 * pi * dynamical_time * sqrt(2 * apsidal / (3 * inertia))


def max_slow_share(rms, threshold):
    if not all(map(isfinite, (threshold, rms))) or threshold <= 0 or rms < 0:
        raise ValueError("Use a positive cutoff and a nonnegative time dispersion")
    return min(1.0, (rms / threshold) ** 2)


def real_floor(angular_frequency, rms):
    """Jensen bound using the concave majorant of 1-cos(sqrt(z))."""
    if not all(map(isfinite, (angular_frequency, rms))) or rms < 0:
        raise ValueError("The root mean square time is nonnegative")
    return cos(min(pi, abs(angular_frequency) * rms))
