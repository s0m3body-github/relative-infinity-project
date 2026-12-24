"""Finite sum of Newtonian source potentials along the two separated matter-wave arms."""

from fractions import Fraction
from functools import lru_cache
from math import asin, asinh, cos, fsum, hypot, pi, sin, sqrt

from gravity.quantum_exchange import bridge

from . import apparatus as a


@lru_cache(maxsize=64)
def disk_strips(distance, panels):
    # Annular strips about the atom axis. Clip each annulus to the offset cylinder disk.
    r = a.RADIUS
    strips = []
    for u, w in a.gauss4(-pi / 2, pi / 2, panels):
        s = distance + r * sin(u)
        angle = 4 * asin(r * cos(u) / (2 * sqrt(distance * s)))
        strips.append((s, w * angle * s * r * cos(u)))
    return tuple(strips)


def integral_radius(radius, x):
    return (x * hypot(radius, x) + radius**2 * asinh(x / radius)) / 2


def layer_potential(z, setup, panels):
    """Positive potential U/G, per component, z relative to cylinder center (kg/m)."""
    h = a.HEIGHT
    top, bottom = z + h / 2, z - h / 2
    cylinders = (
        6
        * a.TUNGSTEN_DENSITY
        * fsum(
            w * (asinh(top / s) - asinh(bottom / s))
            for center in (2 * a.RADIUS, 2 * sqrt(3) * a.RADIUS)
            for s, w in disk_strips(center * setup.cylinder_circle_scale, panels)
        )
    )
    if setup.center_mass_shift_kg:
        cylinder_kg = pi * a.RADIUS**2 * h * a.TUNGSTEN_DENSITY
        point_kernel = 6 * sum(
            1 / hypot(z, d * setup.cylinder_circle_scale)
            for d in (2 * a.RADIUS, 2 * sqrt(3) * a.RADIUS)
        )
        cylinders += setup.center_mass_shift_kg * (
            point_kernel - cylinders / cylinder_kg
        )
    support = []
    for ri, ro, height, offset, rho in a.rings():
        up, down = top - offset + height / 2, top - offset - height / 2
        support.append(
            2
            * pi
            * rho
            * (
                integral_radius(ro, up)
                - integral_radius(ro, down)
                - integral_radius(ri, up)
                + integral_radius(ri, down)
            )
        )
    hardware = (a.HARDWARE_KG / 2) / hypot(
        setup.hardware_radius, top - setup.hardware_above_platform
    )
    return cylinders, fsum(support), hardware


def contributions(setup=a.NOMINAL, panels=6, gravity=a.G, time_panels=None):
    """C-minus-F of lower-minus-upper, averaged over sign-corrected recoil directions."""
    recoil = a.HBAR * a.K / a.RECOIL_MASS
    mass_ratio = float(
        bridge.source_mass(bridge.C**2)
    )  # active mass / nominal inertial kg
    atom_charge = float(bridge.source_mass(Fraction(str(a.RECOIL_MASS)) * bridge.C**2))
    factor = gravity * mass_ratio * atom_charge / a.HBAR
    totals = [[], [], []]
    T = setup.pulse_spacing
    for heights, cfg_sign in ((setup.close, 1), (setup.far, -1)):
        for apex, cloud_sign in (
            (setup.apex_offset, 1),
            (setup.apex_offset + setup.cloud_separation, -1),
        ):
            for t, w in a.times(setup, panels if time_panels is None else time_panels):
                base = apex - setup.earth_g * (t - T - setup.apex_delay) ** 2 / 2
                for direction in (-1, 1):
                    v = direction * recoil
                    sign_w = cfg_sign * cloud_sign * direction * w / 2
                    for center in heights:
                        arm1 = layer_potential(
                            base + v * min(t, T) - center, setup, panels
                        )
                        arm2 = layer_potential(
                            base + v * max(0, t - T) - center, setup, panels
                        )
                        for terms, p, q in zip(totals, arm1, arm2, strict=True):
                            terms.append(sign_w * (p - q))
    return tuple(factor * fsum(terms) for terms in totals)


def phase(setup=a.NOMINAL, panels=6, gravity=a.G, time_panels=None):
    return fsum(contributions(setup, panels, gravity, time_panels))
