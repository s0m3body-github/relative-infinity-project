"""Finite square-pulse propagator in the rotating frame of the two carriers."""

import numpy as np

from .sequence import A, B, COMMON, PLAIN, PREP, PI_TIME


def propagate(d01, d12, seq, spacing=0.36, clock="center"):
    """Batched unitary; energies in MHz, interval in us.

    In center mode each pulse is symmetric within its slot. Phase after
    the final pulse affects coherences only. In gap mode the parameter is
    the edge-to-edge free interval.
    """
    d01, d12 = np.broadcast_arrays(d01, d12)
    levels = np.stack((np.zeros_like(d01), d01, d01 + d12), axis=-1)
    u = np.broadcast_to(np.eye(3, dtype=complex), levels.shape + (3,)).copy()
    for i, angle, phase in seq:
        j = i + 1
        length = angle * PI_TIME
        free = spacing - length if clock == "center" else spacing
        if free < -1e-12:
            raise ValueError("Overlapping pulses")
        wait = np.exp(-1j * np.pi * free * levels)[..., None]
        u *= wait
        a, b = levels[..., i], levels[..., j]
        delta = (b - a) * 2 * np.pi
        omega = np.pi / PI_TIME
        f = np.hypot(omega, delta)
        s = np.sin(length * f / 2) / f
        c = np.cos(length * f / 2)
        carrier = np.exp(1j * np.pi * phase)
        phase_ab = np.exp(-1j * np.pi * (a + b) * length)[..., None]
        left, right = u[..., i, :].copy(), u[..., j, :].copy()
        u[..., i, :] = phase_ab * (
            (c + 1j * delta * s)[..., None] * left
            - (1j * omega * s * carrier.conjugate())[..., None] * right
        )
        u[..., j, :] = phase_ab * (
            (c - 1j * delta * s)[..., None] * right
            - (1j * omega * s * carrier)[..., None] * left
        )
        spectator = 3 - i - j
        u[..., spectator, :] *= np.exp(-2j * np.pi * levels[..., spectator] * length)[
            ..., None
        ]
        u *= wait
    return u


def ideal_error(seq):
    u = propagate(0.0, 0.0, seq)
    f = np.exp(2j * np.pi * np.outer(np.arange(3), np.arange(3)) / 3) / np.sqrt(3)
    return np.max(np.abs(u - u[0, 0] / f[0, 0] * f))
