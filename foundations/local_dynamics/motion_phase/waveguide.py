"""Paulusse et al. R-70 waveguide. Predict fringe cycles per square root of mW."""

from math import sqrt

from .coupling import MU_B_OVER_H
from .polarization.selection import RB_GI, RB_GS
from .angular import weight

SOURCE = "https://arxiv.org/pdf/physics/0503111"
LIGHT_SPEED = 299792458
MU_0 = 1.25663706127e-6  # SI, numerical precision exceeds the apparatus precision
WIDTH, HEIGHT = 0.034849, 0.015799
CLOCK_HZ, TRANSIT_S = 6834682611, 0.014


def slope(reference=False):
    cutoff = LIGHT_SPEED / (2 * WIDTH)
    impedance = MU_0 * LIGHT_SPEED / sqrt(1 - (cutoff / CLOCK_HZ) ** 2)
    # TE10 integral of sin² across the broad wall and time-average of cos².
    field = MU_0 * sqrt(4e-3 / (WIDTH * HEIGHT * impedance))
    stretched_moment = sqrt(3 / 8) * (RB_GS - RB_GI)
    # The product-spin clock states have equal and opposite electron-spin amplitudes.
    moment = (
        (RB_GS - RB_GI) / 2 if reference else stretched_moment * sqrt(weight(1, 0, 0))
    )
    return TRANSIT_S * float(MU_B_OVER_H) * moment * field
