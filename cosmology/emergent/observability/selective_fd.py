"""Periodic Hamiltonian evolution with signed phase-selective coupling g."""

import numpy as np


def _dx(a, n):
    """Sixth-order centered first derivative along the spatial axis."""
    return (n / 60) * (
        45 * (np.roll(a, -1, axis=-1) - np.roll(a, 1, axis=-1))
        - 9 * (np.roll(a, -2, axis=-1) - np.roll(a, 2, axis=-1))
        + np.roll(a, -3, axis=-1) - np.roll(a, 3, axis=-1)
    )


def _dxx(f, n):
    """Direct sixth-order centered second derivative of the real field."""
    return (n * n / 180) * (
        -490 * f
        + 270 * (np.roll(f, -1) + np.roll(f, 1))
        - 27 * (np.roll(f, -2) + np.roll(f, 2))
        + 2 * (np.roll(f, -3) + np.roll(f, 3))
    )


def _y(a):
    """Apply the Hermitian matrix Y to each two-component column."""
    return np.stack((-1j * a[1], 1j * a[0]))


def rhs(state, n, g, k, omega, w, lam):
    """Return time derivatives in the order (u, v, f, pi, q, s)."""
    u, v, f, pi, q, s = state
    uu = np.abs(u)**2
    vv = np.abs(v)**2
    j2 = uu[1] - vv[1]
    coupling = g * f**2
    yv = _y(v)

    # The u* and v* derivatives of the interaction are i g f² Yv
    # and -i g f² Yu. Multiply by -i for the two time derivatives.
    du = -_dx(u, n) + 1j * (vv.sum(axis=0) * u - v) + coupling * yv
    dv = _dx(v, n) + 1j * (uu.sum(axis=0) * v - u) - coupling * _y(u)
    du[1] += 1j * lam * j2 * u[1]
    dv[1] -= 1j * lam * j2 * v[1]

    # Hermiticity gives v†Yu = (u†Yv)*, hence H_int = -2 g f² Im(u†Yv).
    # The force on pi is the negative f derivative of this same energy.
    overlap = (u.conj() * yv).sum(axis=0).imag
    dpi = _dxx(f, n) - omega**2 * f - k * q + 4 * g * f * overlap
    ds = -w**2 * q - k * f
    return du, dv, pi.copy(), dpi, s.copy(), ds


def step(state, n, dt, g, k, omega, w, lam):
    """Advance all six fields together by one classical RK4 step."""
    args = (n, g, k, omega, w, lam)

    def stage(rate, scale):
        trial = tuple(a + scale * da for a, da in zip(state, rate))
        return rhs(trial, *args)

    k1 = rhs(state, *args)
    k2 = stage(k1, dt / 2)
    k3 = stage(k2, dt / 2)
    k4 = stage(k3, dt)
    return tuple(
        a + (dt / 6) * (b + 2 * c + 2 * d + e)
        for a, b, c, d, e in zip(state, k1, k2, k3, k4)
    )
