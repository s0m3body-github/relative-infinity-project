"""Local charge matrix elements and recoil on a finite translation-invariant lattice."""

from fractions import Fraction as F
from math import comb

from gravity.static_fields.finite_gravity import rational


def orbital(degree, contrast):
    """Positive column probabilities of a reflection-symmetric transverse dimer."""
    contrast = rational(contrast)
    if not isinstance(degree, int) or degree < 2 or degree % 2 or abs(contrast) >= 1:
        raise ValueError("Use a positive even degree and a subunit contrast.")
    return tuple(
        F(comb(degree, j), 2**degree) * (1 + contrast * (-1) ** j)
        for j in range(degree + 1)
    )


def moment(probabilities, power):
    centre = F(len(probabilities) - 1, 2)
    return sum(p * (j - centre) ** power for j, p in enumerate(probabilities))


def staggered(weights):
    """Amplitude at momentum pi/h, with the phase at the first site set to zero."""
    return sum((-1) ** j * p for j, p in enumerate(weights))


def parity_rate_bound(kinetic_over_t):
    x = rational(kinetic_over_t)
    if not 0 <= x <= 4:
        raise ValueError(
            "The one-direction nearest-neighbour kinetic energy lies between 0 and 4t."
        )
    return x * (1 - x / 4)


def recoil_energy(t, cosine, law):
    t, c = map(rational, (t, cosine))
    if abs(c) > 1 or t < 0:
        raise ValueError("Use a physical momentum cosine and a nonnegative hopping.")
    if law == "laplacian":
        return 2 * t * (1 - c)
    if law == "centred":
        return t * (1 - c * c)
    raise ValueError("Select laplacian or centred recoil.")


def half_zone_floor(t, photon_scale, law):
    """Minimum final energy of a recoiling atom plus a centred photon on |q| in [pi/2,pi]."""
    t, scale = map(rational, (t, photon_scale))
    if scale < 0:
        raise ValueError("Use a nonnegative photon energy scale.")
    return min(recoil_energy(t, -1, law), recoil_energy(t, 0, law) + scale)
