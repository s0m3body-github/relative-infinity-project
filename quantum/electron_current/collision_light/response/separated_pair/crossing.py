"""Transfer angle for two stored contact records on the original material calibration."""

from math import sqrt
from ..channel_transfer import compact


def angle(mode, calibrated, energy, run=None):
    if energy <= 0:
        raise ValueError("An incident beam has positive energy")
    if mode == "per-encounter":
        return calibrated
    if mode == "transit":
        return calibrated * sqrt(100 / energy)
    if mode == "orbital":
        return compact.orbital_angle(run, calibrated, energy)
    raise ValueError(mode)
