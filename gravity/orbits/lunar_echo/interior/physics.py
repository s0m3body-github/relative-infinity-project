"""Mantle angular momentum with a first-order time lag, and independent core momentum."""

import numpy as np
from numba import njit
from scipy.interpolate import make_interp_spline

from gravity.orbits.mercury.ranges import DAY

from ..attitude.physics import figure_load, precession
from ..rotation.propagation import ephemeris
from ..rotation.physics import material, quaternion_matrix
from ..rotation.propagation import (
    ABSCISSA,
    COEFF,
    LOVE,
    MASSES,
    MOON_RADIUS,
    TOTAL,
    A,
    B,
    external_loads,
)
from ..rotation.propagation import Path as RigidPath

K2 = 0.02405  # GL0660B tracking solution, Konopliv et al. (2013).
CORE_FRACTION, FLATTENING = COEFF["IFAC"], COEFF["COBLAT"]
IDENTITY = np.eye(3)


def shell_moment(inner, outer, density):
    """Polar moment of a uniform spherical shell in consistent length/mass units."""
    return 8 * np.pi / 15 * density * (outer**5 - inner**5)


def seismic_fraction(outer_km=330.0, inner_km=240.0):
    # Weber et al. seismic interface radii and assumed liquid density.
    # The independent rotor here contains only material between the interfaces.
    lunar_mass = MASSES[10] * 1e9 / 6.67430e-11
    polar_moment = material()[0][2] * lunar_mass * (MOON_RADIUS * 1000) ** 2
    return shell_moment(inner_km * 1000, outer_km * 1000, 5100.0) / polar_moment


@njit(cache=True)
def tide_tensor(r, v, coefficient):
    """Equilibrium inertia / MR² and its derivative for body-frame position and velocity."""
    distance = np.sqrt(r @ r)
    n = r / distance
    radial = v @ n
    normal_rate = (v - radial * n) / distance
    amplitude = -coefficient / distance**3
    tensor = amplitude * (np.outer(n, n) - IDENTITY / 3)
    rate = amplitude * (np.outer(normal_rate, n) + np.outer(n, normal_rate))
    return tensor, rate - 3 * radial / distance * tensor


@njit(cache=True)
def tensor_gradient(tensor, n):
    """Dimensionless quadrupole potential gradient and torque on the deformed body."""
    product = tensor @ n
    gradient = -3 * product + 7.5 * (product @ n) * n
    return gradient, 3 * np.cross(n, product)


@njit(cache=True)
def core_exchange(omega, core_spin, inertia, friction):
    """Mantle torque and derivative of core momentum in the moving mantle frame."""
    pressure = (inertia[2] - inertia[0]) * core_spin[2]
    torque = friction * (core_spin - omega)
    torque[0] -= pressure * core_spin[1]
    torque[1] += pressure * core_spin[0]
    return torque, -torque - np.cross(omega, inertia * core_spin)


@njit(cache=True)
def deformation(rotation, r, v, sun, sun_speed, omega, lag, k2):
    elastic = np.zeros((3, 3))
    rate = np.zeros((3, 3))
    for pos, vel, mass in ((-r, -v, MASSES[9]), (sun, sun_speed, MASSES[0])):
        body = rotation.T @ pos
        velocity = rotation.T @ vel - np.cross(omega, body)
        tensor, change = tide_tensor(
            body, velocity, k2 * MOON_RADIUS**3 * mass / MASSES[10]
        )
        elastic += tensor
        rate += change
    return elastic, elastic - lag * rate


@njit(cache=True)
def angular_velocity(h, inertia, deformation_tensor):
    # The tide is below one part in a million of the permanent inertia.
    # This second substitution leaves a relative remainder of order (D/I)^3.
    omega = h / inertia
    omega = (h - deformation_tensor @ omega) / inertia
    return (h - deformation_tensor @ omega) / inertia


@njit(cache=True)
def rhs(
    t,
    y,
    spacing,
    table,
    moments,
    cosine,
    sine,
    core,
    lag,
    drag,
    k2,
    figure=False,
    geodetic=0,
):
    a, torque, rot, sun, sun_speed = external_loads(t, y, spacing, table, cosine, sine)
    r, speed, q, h = y[:3], y[3:6], y[6:10], y[10:13]
    mantle = moments - core
    omega = h / mantle
    if lag >= 0:
        eq, tensor = deformation(rot, r, speed, sun, sun_speed, omega, lag, k2)
        omega = angular_velocity(h, mantle, tensor)
        eq, tensor = deformation(rot, r, speed, sun, sun_speed, omega, lag, k2)
        omega = angular_velocity(h, mantle, tensor)
        for vector, mass in ((-r, MASSES[9]), (sun, MASSES[0])):
            distance = np.sqrt(vector @ vector)
            n = rot.T @ (vector / distance)
            _, added = tensor_gradient(tensor, n)
            torque += mass * DAY**2 / distance**3 * added
        distance = np.sqrt(r @ r)
        # Replace the instantaneous lunar quadrupole already in external_loads.
        difference = tensor - (LOVE[1] / k2) * eq
        grad, _ = tensor_gradient(difference, rot.T @ (r / distance))
        a += TOTAL * DAY**2 * MOON_RADIUS**2 / distance**4 * (rot @ grad)
    if figure:
        inertia = np.diag(moments)
        if lag >= 0:
            inertia += tensor
        p, _ = ephemeris(t, spacing, table)
        acc, moment = figure_load(rot.T @ r, rot.T @ p[10], inertia)
        a += rot @ acc
        torque += moment
    out = np.zeros(16)
    if core[2] > 0:
        transfer, out[13:16] = core_exchange(omega, y[13:16] / core, core, drag)
        torque += transfer
    out[:3], out[3:6] = speed, a
    out[6:9] = 0.5 * (q[3] * omega + np.cross(q[:3], omega))
    out[9] = -0.5 * (q[:3] @ omega)
    out[10:13] = torque - np.cross(omega, h)
    if geodetic:
        nu = geodetic * (rot.T @ precession(r, speed, sun))
        out[10:13] += np.cross(nu, h)
        out[13:16] += np.cross(nu, y[13:16])
    return out


@njit(cache=True, nogil=True)
def evolve(
    initial,
    duration,
    step,
    spacing,
    table,
    moments,
    cc,
    ss,
    core,
    lag,
    drag,
    k2,
    figure=False,
    geodetic=0,
):
    count = round(duration / step)
    if abs(count * step - duration) > 1e-8:
        raise ValueError("Integration interval must contain whole steps")
    states = np.empty((count + 1, 16))
    states[0] = initial
    lost = np.zeros(16)
    stages = np.empty((12, 16))
    for i in range(count):
        for j in range(12):
            state = states[i].copy()
            if j:
                state += step * (A[j, :j] @ stages[:j])
            stages[j] = rhs(
                (i + ABSCISSA[j]) * step,
                state,
                spacing,
                table,
                moments,
                cc,
                ss,
                core,
                lag,
                drag,
                k2,
                figure,
                geodetic,
            )
        change = step * (B @ stages) - lost
        states[i + 1] = states[i] + change
        lost = (states[i + 1] - states[i]) - change
    return states


class Path(RigidPath):
    def __init__(
        self,
        base,
        core_spin,
        start,
        end,
        step,
        spacing,
        table,
        lag,
        drag,
        k2=K2,
        core_fraction=CORE_FRACTION,
        figure=False,
        geodetic=0,
    ):
        moments, cc, ss = material()
        core = np.zeros(3)
        if drag >= 0:
            core = (
                moments[2]
                * core_fraction
                * np.array([1 - FLATTENING, 1 - FLATTENING, 1.0])
            )
        omega = base[10:13]
        rotation = quaternion_matrix(base[6:10])
        h = (moments - core) * omega
        if lag >= 0:
            _, _, _, sun, sv = external_loads(0.0, base, spacing, table, cc, ss)
            _, tensor = deformation(
                rotation, base[:3], base[3:6], sun, sv, omega, lag, k2
            )
            h += tensor @ omega
        states = evolve(
            np.r_[base[:10], h, core * core_spin],
            end - start,
            step,
            spacing,
            table,
            moments,
            cc,
            ss,
            core,
            lag,
            drag * moments[2] * COEFF["KVC"],
            k2,
            figure,
            geodetic,
        )
        self.norm_drift = float(
            np.max(np.abs(np.linalg.norm(states[:, 6:10], axis=1) - 1))
        )
        self.spline = make_interp_spline(
            start + step * np.arange(len(states)), states, k=7
        )
