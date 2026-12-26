"""Conventional kinematic prediction on the same independent calibration."""
from math import hypot

from .contracts import Beam, Lifetime


def time_dilation(beam: Beam) -> Lifetime:
    rest, speed = beam.gamma * beam.rest_error, beam.rest * beam.gamma_error
    return Lifetime(beam.gamma * beam.rest, hypot(rest, speed), 0.0, rest + speed)
