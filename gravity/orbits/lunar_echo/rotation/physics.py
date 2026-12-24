"""Permanent lunar mass moments, torques, and orientation in the DE421 principal axes."""

import numpy as np
from numba import njit
from scipy.spatial.transform import Rotation

from gravity.orbits.mercury.ranges import DAY, header_constants

from ..dynamics import harmonics


def material():
    h = header_constants("de421")
    beta, gamma = h["LBET"], h["LGAM"]
    polar = 4 * h["C22M"] / gamma
    middle = (1 + gamma) * polar / (1 + beta)
    moments = np.array([middle - gamma * polar, middle, polar])
    cosine, sine = np.zeros((5, 5)), np.zeros((5, 5))
    cosine[2, 0], cosine[2, 2] = -h["J2M"], h["C22M"]
    for degree in (3, 4):
        cosine[degree, 0] = -h[f"J{degree}M"]
        for m in range(1, degree + 1):
            cosine[degree, m] = h[f"C{degree}{m}M"]
            sine[degree, m] = h[f"S{degree}{m}M"]
    return moments, cosine, sine


def rotation_seed(pck, epoch):
    """Body-to-inertial quaternion and body spin in radians per TDB day at one instant."""
    angles, rates = pck.segments[0].compute(2451545.0, epoch, True)
    _, theta, psi = angles
    phi_dot, theta_dot, psi_dot = rates * DAY
    omega = np.array(
        [
            phi_dot * np.sin(theta) * np.sin(psi) + theta_dot * np.cos(psi),
            phi_dot * np.sin(theta) * np.cos(psi) - theta_dot * np.sin(psi),
            phi_dot * np.cos(theta) + psi_dot,
        ]
    )
    return Rotation.from_euler("ZXZ", angles).as_quat(), omega


higher_harmonics = njit(cache=True)(harmonics)


@njit(cache=True)
def shape_effect(n, distance, radius, cosine, sine):
    """Gradient at companion per unit host GM, and body torque per unit companion GM MR²."""
    j2, c22 = -cosine[2, 0], cosine[2, 2]
    tensor_n = np.array(
        [(j2 / 2 + 3 * c22) * n[0], (j2 / 2 - 3 * c22) * n[1], -j2 * n[2]]
    )
    weight = (radius / distance) ** 2 / distance**2
    gradient = weight * (2 * tensor_n - 5 * (n @ tensor_n) * n)
    for degree in (3, 4):
        _, grad = higher_harmonics(
            degree, n, cosine[degree, : degree + 1], sine[degree, : degree + 1]
        )
        weight *= radius / distance
        gradient += weight * grad
    return gradient, -distance / radius**2 * np.cross(n, gradient)


@njit(cache=True)
def quaternion_matrix(q):
    x, y, z, w = q / np.sqrt(q @ q)
    return np.array(
        [
            [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
        ]
    )


@njit(cache=True)
def rotation_rhs(q, omega, moments, torque):
    qdot = np.empty(4)
    qdot[:3] = 0.5 * (q[3] * omega + np.cross(q[:3], omega))
    qdot[3] = -0.5 * (q[:3] @ omega)
    return qdot, (torque - np.cross(omega, moments * omega)) / moments
