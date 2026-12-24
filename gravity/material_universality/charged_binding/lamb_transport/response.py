"""First-order orbital energies for the positive 2S(F=0)–2P(F=1) emission interval."""

from fractions import Fraction as F
from functools import lru_cache

from gravity.static_fields.finite_gravity import rational

from ..dynamics import short_range
from ..hydrogen_height.response import hyperfine_parts, normalized_null
from ..rydberg_transport.response import exponential_observations


def orbital_gap(b):
    length = 1 / rational(b)
    return short_range((2, 0), length) - short_range((2, 1), length)


def gain(profile):
    """Absolute emission shift per absolute ground ionization shift, static spin structure."""
    delta = sum(
        c * orbital_gap(b)
        for c, b in zip(profile["weights"], profile["inverse_ranges"], strict=True)
    )
    return 2 * delta / profile["threshold"]


@lru_cache
def blind_extension():
    """Keep the original three optical intervals, 1S Fermi contact and the new orbital gap fixed."""
    rates = [2 * F(3, 2) ** j - 2 for j in range(2, 9)]
    columns = []
    for j, b in enumerate(rates, 2):
        optical, _ = exponential_observations(b)
        part, log_coeff, _ = hyperfine_parts(b)
        columns.append(optical + [part, j * log_coeff, orbital_gap(b)])
    rows = list(map(list, zip(*columns, strict=True)))
    weights = normalized_null(rows)

    def weighted(values):
        return sum(c * v for c, v in zip(weights, values, strict=True))

    return {
        "inverse_ranges": rates,
        "weights": weights,
        "threshold": weighted([exponential_observations(b)[1] for b in rates]),
        "clock_terms": [weighted(row) for row in rows[:5]],
    }


def local_line_change(early_u, late_u, local_khz, intrinsic_slope):
    """Two finite readouts per local reference tick on the common weak-lapse branch."""
    base, intrinsic = map(rational, (local_khz, intrinsic_slope))

    def read(u):
        u = rational(u)
        reference_rate = 1 + u
        if reference_rate <= 0:
            raise ValueError("Both epochs require positive reference clock rates")
        signal_rate = reference_rate * (base + intrinsic * u)
        return signal_rate / reference_rate

    return read(late_u) - read(early_u)
