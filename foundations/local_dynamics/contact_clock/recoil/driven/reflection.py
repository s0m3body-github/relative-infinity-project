"""Elastic velocity kick: reflect half-energy packets and recover them at the centre."""

from fractions import Fraction as Q

from foundations.finite_math.relative_infinity_toolkit_v02 import log_interval
from gravity.static_fields.finite_gravity import rational

from .echo import B, R, rational_terms
from .source import START, WIDTH, A, cumulative, polynomial_integral, profile


def ledger(time):
    t = rational(time)
    launched, hit, back = (cumulative(t - n * A) for n in range(3))
    outgoing = (launched - hit) / 2
    incoming = (hit - back) / 2
    return {
        "body_plus": hit,
        "body_minus": -hit,
        "photon_plus": outgoing - incoming,
        "right_drive_reaction": -(launched + back) / 2,
        "drive_energy": back - launched,
        "body_mass_change": 0,
        "energy_change": 2 * (outgoing + incoming) + back - launched,
    }


def difference_rational(tau, separation=A, radius=R):
    """Clock and endpoint change for reflection minus absorption at leading recoil order."""
    arrival = separation + radius
    u = 2 - tau
    d = u - 1
    v = u - arrival
    late = d - 2 * separation
    rb = 1 / radius
    clock = -(d + late - 2 * v / radius)
    displacement = (
        -(d + late)
        - (d * d + late * late) / 2
        + 2 * v * rb / radius
        + v * v * rb / radius**2
        - 4 * separation * (rb / arrival - 1)
        + 4 * (rb - 1)
    )
    return clock - displacement


def clock():
    rational_part = polynomial_integral(
        lambda t: profile(t) * (sum(rational_terms(t)) + difference_rational(t)),
        START,
        START + WIDTH,
        11,
    )
    log = log_interval(1 / B, Q(1, 10**14))
    return {
        "bounds": (rational_part + 4 * log["low"], rational_part + 4 * log["high"]),
        "rational": rational_part,
        "log_argument": 1 / B,
    }
