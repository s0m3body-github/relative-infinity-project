"""Independent boundary and normalization identities in atomic units."""

from cmath import exp
from math import cos, sin


def outgoing_derivative(j, k, r):
    """Logarithmic derivative of r h^(1)_j(kr) without an overflowing irregular Bessel function."""
    if j < 0 or min(k, r) <= 0:
        raise ValueError("An open radial wave needs k,r > 0 and j >= 0")
    x = k * r
    ratio = 1 / x - 1j
    for order in range(1, j + 1):
        ratio = (2 * order + 1) / x - 1 / ratio
    return k * ((j + 1) / x - ratio)


def well_s_matrix(k, inside, radius):
    if min(k, inside, radius) <= 0:
        raise ValueError(
            "The square-well control needs positive wave numbers and radius"
        )
    # Match the regular inner sine and its derivative to incoming and outgoing waves.
    z = inside * cos(inside * radius) + 1j * k * sin(inside * radius)
    return exp(-2j * k * radius) * z / z.conjugate()
