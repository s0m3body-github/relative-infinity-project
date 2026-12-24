"""Simultaneous integration of the relative orbit, mantle attitude and angular momentum."""

import erfa
import numpy as np
from numba import njit
from scipy.integrate._ivp import dop853_coefficients as dop
from scipy.interpolate import make_interp_spline
from scipy.spatial.transform import Rotation

from gravity.orbits.mercury.ranges import DAY, C, epv, header_constants

from ..dynamics import EXTERNAL
from ..light_time import MU
from .physics import material, quaternion_matrix, rotation_rhs, shape_effect

MASSES = np.array([MU[i] for i in (*EXTERNAL, 399, 301)])
COEFF = header_constants("de421")
EARTH_RADIUS, MOON_RADIUS = COEFF["RE"], COEFF["AM"]
EARTH_ZONAL = np.array([COEFF[f"J{k}E"] for k in (2, 3, 4)])
LOVE = np.array([COEFF["K2E2"], COEFF["K2M"]])
TOTAL = MU[399] + MU[301]
A, B, ABSCISSA = dop.A[:12, :12].copy(), dop.B.copy(), dop.C[:12].copy()


def environment(ep, start, end, spacing):
    days = np.arange(start, end + 2 * spacing, spacing)
    states = np.array([epv(ep, b, 2451545.0, days, True) for b in (*EXTERNAL, 3)])
    pos, vel = states.transpose(1, 3, 0, 2)
    pos[:, :-1] -= pos[:, -1:]
    vel[:, :-1] -= vel[:, -1:]
    pole = erfa.c2i06a(2451545.0, days)[:, 2, :]
    return np.ascontiguousarray(
        np.concatenate(
            (
                np.concatenate((pos, vel), axis=2),
                np.concatenate((pole, np.gradient(pole, spacing, axis=0)), axis=1)[
                    :, None, :
                ],
            ),
            axis=1,
        )
    )


@njit(cache=True)
def ephemeris(offset, spacing, table):
    i = int(offset / spacing)
    s = offset / spacing - i
    p0, p1 = table[i, :, :3], table[i + 1, :, :3]
    v0, v1 = table[i, :, 3:], table[i + 1, :, 3:]
    # Form the small difference before applying Hermite weights to distant planets.
    d = p1 - p0
    p = p0 + s * s * (3 - 2 * s) * d + spacing * s * (1 - s) * ((1 - s) * v0 - s * v1)
    v = (
        6 * s * (1 - s) / spacing * d
        + (1 - 4 * s + 3 * s * s) * v0
        + s * (3 * s - 2) * v1
    )
    return p, v


@njit(cache=True)
def relative_point_mass(x, v):
    """The two barycentric EIH accelerations used in mercury.tracking.point_mass, beta=gamma=1."""
    count = len(x)
    acc = np.zeros((count, 3))
    potential = np.zeros(count)
    for i in range(count):
        for j in range(i):
            d = x[j] - x[i]
            inv = 1 / np.sqrt(d @ d)
            a = inv**3 * d
            acc[i] += MASSES[j] * a
            acc[j] -= MASSES[i] * a
            potential[i] += MASSES[j] * inv
            potential[j] += MASSES[i] * inv
    relative = acc[-1] - acc[-2]
    for i, sign in ((count - 1, 1.0), (count - 2, -1.0)):
        for j in range(count):
            if j == i:
                continue
            d = x[i] - x[j]
            inv = 1 / np.sqrt(d @ d)
            dv = d @ v[j]
            factor = (
                -4 * potential[i]
                - potential[j]
                + v[i] @ v[i]
                + 2 * (v[j] @ v[j])
                - 4 * (v[i] @ v[j])
                - 1.5 * (dv * inv) ** 2
                - 0.5 * (d @ acc[j])
            )
            relative += (
                sign
                * MASSES[j]
                * inv
                / C**2
                * (
                    inv**2 * (-factor * d + (4 * (d @ v[i]) - 3 * dv) * (v[i] - v[j]))
                    + 3.5 * acc[j]
                )
            )
    return relative


@njit(cache=True)
def external_loads(t, y, spacing, table, cosine, sine):
    r, speed, q = y[:3], y[3:6], y[6:10]
    radius = np.sqrt(r @ r)
    n = r / radius
    p, velocities = ephemeris(t, spacing, table)
    x = p.copy()
    v = velocities.copy()
    for i, fraction in ((9, -MASSES[10] / TOTAL), (10, MASSES[9] / TOTAL)):
        x[i] = fraction * r
        v[i] = fraction * speed
    v = (v + velocities[9]) / DAY
    a = relative_point_mass(x, v)
    pole = p[10]
    z = pole @ n
    # Earth's stationary figure, using the same unnormalised zonals as the parent study.
    for ell, legendre, slope in (
        (2, (3 * z * z - 1) / 2, 3 * z),
        (3, (5 * z**3 - 3 * z) / 2, (15 * z * z - 3) / 2),
        (4, (35 * z**4 - 30 * z * z + 3) / 8, (35 * z**3 - 15 * z) / 2),
    ):
        a -= (
            TOTAL
            / radius**2
            * (EARTH_RADIUS / radius) ** ell
            * EARTH_ZONAL[ell - 2]
            * (slope * (pole - z * n) - (ell + 1) * legendre * n)
        )
    rotation = quaternion_matrix(q)
    moon_to_earth = rotation.T @ -n
    gradient, earth_torque = shape_effect(
        moon_to_earth, radius, MOON_RADIUS, cosine, sine
    )
    a -= TOTAL * (rotation @ gradient)
    sun = x[0] - x[-1]
    ds = np.sqrt(sun @ sun)
    _, sun_torque = shape_effect(rotation.T @ (sun / ds), ds, MOON_RADIUS, cosine, sine)
    torque = DAY**2 * (MASSES[9] * earth_torque + MASSES[0] * sun_torque)
    for j in range(2):
        host = 9 + j
        size = EARTH_RADIUS if j == 0 else MOON_RADIUS
        for other in (0, 19 - host):
            to = x[other] - x[host]
            distance = np.sqrt(to @ to)
            axis = to / distance
            scale = (
                0.5 * LOVE[j] * (MASSES[other] / MASSES[host]) * (size / distance) ** 3
            )
            product = scale * (3 * (axis @ n) * axis - n)
            a += TOTAL * size**2 / radius**4 * (2 * product - 5 * (product @ n) * n)
    tangent = speed - (speed @ n) * n
    recession = 0.03814 / (1000 * 365.25 * DAY)
    a += (
        0.5
        * np.sqrt(TOTAL / 384400.0**3)
        * recession
        * tangent
        / np.sqrt(tangent @ tangent)
    )
    return a * DAY**2, torque, rotation, sun, (v[0] - v[10]) * DAY


@njit(cache=True)
def derivative(t, y, spacing, table, moments, cosine, sine):
    acceleration, torque, _, _, _ = external_loads(t, y, spacing, table, cosine, sine)
    out = np.empty(13)
    out[:3], out[3:6] = y[3:6], acceleration
    out[6:10], out[10:] = rotation_rhs(y[6:10], y[10:], moments, torque)
    return out


@njit(cache=True, nogil=True)
def integrate(initial, duration, step, spacing, table, moments, cosine, sine):
    """Fixed eighth-order DOP853 steps with compensated state accumulation."""
    count = round(duration / step)
    if abs(count * step - duration) > 1e-8:
        raise ValueError("Integration interval must contain whole steps")
    states = np.empty((count + 1, 13))
    states[0] = initial
    lost = np.zeros(13)
    k = np.empty((12, 13))
    for i in range(count):
        for j in range(12):
            stage = states[i].copy()
            if j:
                stage += step * (A[j, :j] @ k[:j])
            k[j] = derivative(
                (i + ABSCISSA[j]) * step, stage, spacing, table, moments, cosine, sine
            )
        change = step * (B @ k) - lost
        states[i + 1] = states[i] + change
        lost = (states[i + 1] - states[i]) - change
    return states


class Path:
    def __init__(self, initial, start, end, step, spacing, table):
        states = integrate(initial, end - start, step, spacing, table, *material())
        self.norm_drift = float(
            np.max(np.abs(np.linalg.norm(states[:, 6:10], axis=1) - 1))
        )
        self.spline = make_interp_spline(
            start + step * np.arange(len(states)), states, k=7
        )

    def position(self, days):
        return self.spline(days)[:, :3]

    def attitude(self, days):
        return Rotation.from_quat(self.spline(days)[:, 6:10])
