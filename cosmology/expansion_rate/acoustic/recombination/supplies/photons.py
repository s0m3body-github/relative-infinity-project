"""Reversible photon work and finite enclosures for a thermal spectrum."""

from fractions import Fraction as F
from functools import lru_cache

from foundations.finite_math.relative_infinity_toolkit_v02 import exp_interval
from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational
from simulator.local import pi_interval

ALPHA = F("0.0072973525643")
MASS_EV = F("510998.95069")
ELECTRONVOLT = F("1.602176634e-19")
KB = F("1.380649e-23") / ELECTRONVOLT
H_EV_S = F("6.62607015e-34") / ELECTRONVOLT
T0 = F("2.7255")


def mixed_work(empty_squared, increment, electrons, scale=10**14):
    """Extra energy paid for one photon when one more electron enters the cell."""
    w2, g = map(rational, (empty_squared, increment))
    if w2 <= 0 or g < 0 or not isinstance(electrons, int) or electrons < 0:
        raise ValueError(
            "A positive empty frequency and nonnegative coupling/count are required."
        )
    if not isinstance(scale, int) or scale < 1:
        raise ValueError("The square-root scale must be a positive integer.")
    if g == 0:
        return F(0), F(0)
    # A finite decimal scale greater than 1/sqrt(w2) makes the lower root positive.
    while w2 * scale**2 < 1:
        scale *= 10
    a = root_bounds(w2 + g * electrons, scale)
    b = root_bounds(w2 + g * (electrons + 1), scale)
    # Rationalization avoids subtracting nearly equal frequencies.
    return g / (a[1] + b[1]), g / (a[0] + b[0])


@lru_cache(maxsize=8)
def planck_moment(terms):
    """Bound the integral of x/(exp(x)-1) using a finite positive sum and tail."""
    if not isinstance(terms, int) or terms < 1:
        raise ValueError("Use a positive integer number of terms.")
    partial = sum(F(1, n * n) for n in range(1, terms + 1))
    return partial + F(1, terms + 1), partial + F(1, terms)


def thermal_energy(temperature, terms=256):
    """Dilute reversible work per nearly free electron, in eV."""
    t = rational(temperature)
    if t < 0:
        raise ValueError("The temperature must be nonnegative.")
    lo, hi = planck_moment(terms)
    pilo, pihi = pi_interval(40)
    scale = 2 * ALPHA * (KB * t) ** 2 / MASS_EV
    return scale * lo / pihi, scale * hi / pilo


def laser_shift(hot, cold, collection):
    hot, cold, f = map(rational, (hot, cold, collection))
    if not 0 <= cold <= hot or not 0 <= f <= 1:
        raise ValueError("Temperatures or optical collection are outside the protocol.")
    level = thermal_energy(1)
    # One atomic excitation requires two photons from this laser.
    factor = f * (hot**2 - cold**2) / (2 * H_EV_S)
    return tuple(factor * x for x in level)


def _exp_upper(x):
    # Relative-error bound on exp(x), obtained by range reduction before powering.
    pieces = max(1, int(x) + 1)
    interval = exp_interval(x / pieces, F(1, 10**12))
    return interval["high"] ** pieces


def band_fraction(
    low_eV, high_eV, *, hot, cold, cosmic, lab_eV_upper, target_eV, deposit_to_photons
):
    """Lower share from a band for a positive unscreened common kernel and passive deposit."""
    lo, hi, th, ta, tc, lab, target, fraction = map(
        rational,
        (
            low_eV,
            high_eV,
            hot,
            cold,
            cosmic,
            lab_eV_upper,
            target_eV,
            deposit_to_photons,
        ),
    )
    if not (0 <= lo < hi and 0 <= ta < th < tc and min(lab, target, fraction) > 0):
        raise ValueError(
            "The spectral band requires positive loads and ordered temperatures."
        )
    ratio = tc / (th - ta) * _exp_upper(lo / KB * (1 / th - 1 / tc))
    soft = lab * ratio / target
    x = hi / (KB * tc)
    # 1/(exp(x)-1) times the polynomial bounds the entire hard Planck-energy tail.
    pieces = int(x) + 1
    exp_lower = exp_interval(x / pieces, F(1, 10**12))["low"] ** pieces
    pilo, _ = pi_interval(40)
    hard = 15 * (x**3 + 3 * x**2 + 6 * x + 6) / (pilo**4 * (exp_lower - 1) * fraction)
    return soft, hard, max(F(0), 1 - soft - hard)
