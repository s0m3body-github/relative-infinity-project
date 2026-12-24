"""Optical velocity and geometry relations for a circular detached binary."""

from math import log10, pi, radians, sin

AU_KM = 149597870.7


def gravity_velocity(acceleration_cgs, period_s, fractional_radius, inclination_deg):
    return (
        acceleration_cgs
        * period_s
        * fractional_radius**2
        * sin(radians(inclination_deg))
        / (2 * pi * 1e5)
    )


def log_gravity(k2_kms, period_s, fractional_radius, inclination_deg):
    return log10(
        k2_kms / gravity_velocity(1.0, period_s, fractional_radius, inclination_deg)
    )


def parallax(theta_uas, period_s, k1_kms, k2_kms, fractional_radius, inclination_deg):
    radius_km = (
        fractional_radius
        * period_s
        * (k1_kms + k2_kms)
        / (2 * pi * sin(radians(inclination_deg)))
    )
    return theta_uas * AU_KM / (1000 * radius_km)


def attenuation(duration_s, period_s):
    x = pi * duration_s / period_s
    return sin(x) / x if x else 1.0
