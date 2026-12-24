"""Independent acceleration integral across the recoil-separated arms, on the symmetry axis."""

from functools import lru_cache
from math import cos, fsum, hypot, pi, sqrt

from . import apparatus as a


@lru_cache(maxsize=32)
def cylinder_columns(scale, panels):
    # Polar coordinates around each cylinder axis, unlike the potential-strip calculation.
    columns = []
    for center in (2 * a.RADIUS * scale, 2 * sqrt(3) * a.RADIUS * scale):
        for r, wr in a.gauss4(0, a.RADIUS, panels):
            for theta, wt in a.gauss4(0, pi, panels * 2):
                d2 = center**2 + r**2 - 2 * center * r * cos(theta)
                columns.append((d2, 12 * a.TUNGSTEN_DENSITY * r * wr * wt))
    return tuple(columns)


def acceleration(z, setup, columns):
    # Independent exact height integral, followed by a radial integral for each annulus.
    x = z + a.HEIGHT / 2
    y = z - a.HEIGHT / 2
    cyl = fsum(w * (1 / sqrt(d2 + x * x) - 1 / sqrt(d2 + y * y)) for d2, w in columns)
    if setup.center_mass_shift_kg:
        cylinder_kg = pi * a.RADIUS**2 * a.HEIGHT * a.TUNGSTEN_DENSITY
        point_field = (
            -6
            * z
            * sum(
                1 / hypot(z, d * setup.cylinder_circle_scale) ** 3
                for d in (2 * a.RADIUS, 2 * sqrt(3) * a.RADIUS)
            )
        )
        cyl += setup.center_mass_shift_kg * (point_field - cyl / cylinder_kg)
    support = 0.0
    for ri, ro, h, d, rho in a.rings():
        top, bot = x - d + h / 2, x - d - h / 2
        support += (
            2
            * pi
            * rho
            * (hypot(ro, top) - hypot(ri, top) - hypot(ro, bot) + hypot(ri, bot))
        )
    dz = x - setup.hardware_above_platform
    hardware = -(a.HARDWARE_KG / 2) * dz / hypot(setup.hardware_radius, dz) ** 3
    return cyl + support + hardware


def phase(setup=a.NOMINAL, panels=3, gravity=a.G):
    T = setup.pulse_spacing
    recoil = a.HBAR * a.K / a.RECOIL_MASS
    columns = cylinder_columns(setup.cylinder_circle_scale, panels)
    contributions = []
    for t, w in a.times(setup, 2 * panels):
        weight = min(t, 2 * T - t)
        fall = setup.earth_g * (t - T - setup.apex_delay) ** 2 / 2
        # The separation-averaged acceleration retains the finite-arm response.
        for u, wu in a.gauss4(-0.5, 0.5, 1):
            for direction in (-1, 1):
                dz = direction * recoil * (t / 2 + u * weight)
                lower = setup.apex_offset + dz - fall
                upper = lower + setup.cloud_separation
                signal = fsum(
                    sign
                    * (
                        acceleration(lower - z, setup, columns)
                        - acceleration(upper - z, setup, columns)
                    )
                    for cfg, sign in ((setup.close, 1), (setup.far, -1))
                    for z in cfg
                )
                contributions.append(w * weight * wu * signal / 2)
    return gravity * a.K * fsum(contributions)
