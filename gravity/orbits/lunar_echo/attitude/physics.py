"""Earth J2–lunar inertia interaction and the geocentric Park et al. spin term."""

import numpy as np
from numba import njit

from gravity.orbits.mercury.ranges import DAY, C

from ..rotation.propagation import EARTH_RADIUS, EARTH_ZONAL, MASSES, MOON_RADIUS, TOTAL


@njit(cache=True)
def contractions(r, pole, inertia):
    d = np.sqrt(r @ r)
    n = r / d
    quad = inertia - np.eye(3) * (np.trace(inertia) / 3.0)
    ip, inn = quad @ pole, quad @ n
    z = pole @ n
    s = 6 * (pole @ ip) - 60 * z * (pole @ inn) + (105 * z * z - 15) * (n @ inn)
    return d, n, ip, inn, z, s


@njit(cache=True)
def figure_potential(r, pole, inertia):
    """Interaction potential per lunar mass divided by terrestrial GM, in inverse km."""
    d, _n, _ip, _inn, _z, s = contractions(r, pole, inertia)
    return -EARTH_ZONAL[0] * EARTH_RADIUS**2 * MOON_RADIUS**2 * s / (4 * d**5)


@njit(cache=True)
def figure_load(r, pole, inertia):
    """Relative acceleration and mantle torque / (lunar mass × radius²), body axes, days."""
    d, n, ip, inn, z, s = contractions(r, pole, inertia)
    grad = (
        -60 * ((pole @ inn) * pole + z * ip)
        + 210 * z * (n @ inn) * pole
        + 2 * (105 * z * z - 15) * inn
    )
    rot = (
        -12 * np.cross(pole, ip)
        + 60 * z * (np.cross(pole, inn) + np.cross(n, ip))
        - 2 * (105 * z * z - 15) * np.cross(n, inn)
    )
    k = EARTH_ZONAL[0] * EARTH_RADIUS**2 * DAY**2 / (4 * d**5)
    return TOTAL * k * MOON_RADIUS**2 / d * (grad - (5 * s + n @ grad) * n), MASSES[
        9
    ] * k * rot


@njit(cache=True)
def precession(r, v, moon_to_sun):
    """Equation 44 in body-independent axes; km, km/day, output radians/day."""
    outward = (
        MASSES[9] * r / (r @ r) ** 1.5
        - MASSES[0] * moon_to_sun / (moon_to_sun @ moon_to_sun) ** 1.5
    )
    return (1.5 / C**2) * np.cross(v, outward)
