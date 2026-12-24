"""Hydrogen recoil in a homogeneous patch, with conserved lattice momentum."""

from fractions import Fraction as F
from math import asin, atan, pi, sqrt

from gravity.quantum_exchange.hydrogen_source import atom
from gravity.static_fields.finite_gravity import rational

from . import current, hydrogen

EV = F("1.602176634e-19")
MASS = atom.ME * (1 + atom.MP_OVER_ME)


def scales(spacing):
    h = hydrogen.BOHR * rational(spacing)
    if h <= 0:
        raise ValueError("Spacing must be positive.")
    return (
        atom.HBAR**2 / (2 * MASS * h * h * EV),
        atom.HBAR * atom.C / (h * EV),
        hydrogen.GAP / EV,
    )


def critical_spacing_squared():
    return 2 * atom.HBAR**2 / (MASS * hydrogen.GAP)


def shell(spacing, law):
    """Return each positive-q root for a gap below midband, or None for a closed short branch."""
    tf, lf, df = scales(spacing)
    if df >= lf:
        raise ValueError(
            "Use a transition below the photon midband for this root pair."
        )
    t, light, gap = map(float, (tf, lf, df))

    def row(q, photon, recoil):
        return {"q_radians": q, "photon_eV": photon, "recoil_eV": recoil, "gap_eV": gap}

    if law == "centred":
        sine = 2 * gap / (light + sqrt(light * light + 4 * t * gap))
        q = asin(sine)
        return row(q, light * sine, t * sine * sine), row(
            pi - q, light * sine, t * sine * sine
        )
    if law != "laplacian":
        raise ValueError("Select laplacian or centred recoil.")
    denom = light + sqrt(light * light + gap * (4 * t - gap))
    x = gap / denom
    ordinary = row(
        2 * atan(x), 2 * light * x / (1 + x * x), 4 * t * x * x / (1 + x * x)
    )
    if df <= current.half_zone_floor(tf, lf, law):
        return ordinary, None
    z = (gap - 4 * t) / denom
    return ordinary, row(
        pi - 2 * atan(z), 2 * light * z / (1 + z * z), 4 * t / (1 + z * z)
    )


def equal_mode_width(spacing):
    """Extra/ordinary width if paired recoil roots have equal integrated photon weights."""
    ordinary, short = shell(spacing, "centred")
    return (
        hydrogen.sampled_current(spacing, short["q_radians"])
        / hydrogen.sampled_current(spacing, ordinary["q_radians"])
    ) ** 2
