"""Numerical cross-check by summing changes between straight worldlines at every scattering event."""

import json

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import beta, betainc

from ..contact import HALF_WIDTH
from ..source import A
from .material import CONTROL, FORECAST, INPUT, START, WIDTH


def audit(pulse, epsilon=0.0, order=24):
    nodes, weights = leggauss(order)
    u = (nodes + 1) / 2
    w = weights / 2
    tr = float(INPUT["sheet_transmission"])
    reflect = (1 - np.sqrt(tr)) ** 2 / tr
    lost = 1 / tr - 1
    b, a = float(HALF_WIDTH), float(A)
    start, width = float(START), float(WIDTH)

    def clock(v, s, x):
        radius = np.hypot(1, x)
        finish = ((3 - s) ** 2 - x * x) / (2 * (3 - s))
        y = 1 + u * (finish - 1)
        age = 3 - s - y
        h = 2 - s - radius

        def potential(U, Y):
            return 1 / np.sqrt((x + v * U) ** 2 + (1 - v * v) * Y * Y)

        ray = 2 * (finish - 1) * np.dot(w, potential(age, y))
        U = radius + u * h
        field = potential(U, 1)
        proper = -h * np.dot(w, field)
        movement = (1 - v * v) * h * h * np.dot(w, (1 - u) * field**3) + h / (
            radius * (radius + v * x)
        )
        return ray + (1 + v * v) * (proper + movement)

    def kick(s, x, v, added_energy, added_momentum):
        slope = clock(v + 1e-22j, s, x).imag / 1e-22
        return (
            added_energy * clock(v, s, x) + (added_momentum - v * added_energy) * slope
        )

    total = 0.0
    for z, weight in zip(u, w):
        tau = start + width * z
        j = betainc(pulse.alpha, pulse.beta, z)
        prior = betainc(pulse.alpha, pulse.beta, z * u)
        mass_position = a + epsilon * width * z * np.dot(w, prior)
        # dX/dtau = (P_plus/P_minus - 1)/2.
        delay = (
            np.expm1((1 + reflect / lost) * np.log1p(2 * lost * epsilon * prior)) / 2
        )
        sheet_position = b + width * z * np.dot(w, delay)
        log_ratio = (1 + reflect / lost) * np.log1p(2 * lost * epsilon * j)
        speed = np.tanh(log_ratio / 2)
        doppler = np.exp(-log_ratio)
        end_t = tau + mass_position
        sheet_t = tau + sheet_position
        center_t = tau + 2 * sheet_position
        value = (clock(1, tau, 0) - clock(0, tau, 0)) / tr
        value += kick(
            end_t, mass_position, epsilon * j / (1 + epsilon * j), 1, 1
        ) - clock(1, end_t, mass_position)
        value += kick(
            sheet_t,
            sheet_position,
            speed,
            lost - reflect * doppler,
            lost + reflect * doppler,
        )
        value += reflect * doppler * clock(-1, sheet_t, sheet_position) - lost * clock(
            1, sheet_t, sheet_position
        )
        value += reflect * doppler * (clock(0, center_t, 0) - clock(-1, center_t, 0))
        density = (
            z ** (pulse.alpha - 1)
            * (1 - z) ** (pulse.beta - 1)
            / beta(pulse.alpha, pulse.beta)
        )
        total += 2 * weight * density * value
    return float(total)


if __name__ == "__main__":
    print(
        json.dumps(
            {
                name: {str(eps): audit(pulse, eps) for eps in (0.0, 1e-12, 1e-4)}
                for name, pulse in (("reference", CONTROL), ("forecast", FORECAST))
            },
            indent=2,
        )
    )
