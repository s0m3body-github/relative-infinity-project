"""Short-time evolution on the periodic interval [-8, 8)."""

import numpy as np


def _rate(state, n, lam):
    """Axes are propagation direction, component and position."""
    # Three periodic ghost cells on each side for the centered derivative.
    z = np.concatenate((state[..., -3:], state, state[..., :3]), axis=-1)
    rate = (n / 60) * (
        45 * (z[..., 4:-2] - z[..., 2:-4])
        - 9 * (z[..., 5:-1] - z[..., 1:-5])
        + (z[..., 6:] - z[..., :-6])
    )
    u, v = state
    uu, vv = np.abs(state)**2
    shift = lam * (uu[1] - vv[1])
    rate[0] *= -1
    rate[0] += 1j * (vv.sum(axis=0) * u - v)
    rate[1] += 1j * (uu.sum(axis=0) * v - u)
    rate[0, 1] += 1j * shift * u[1]
    rate[1, 1] -= 1j * shift * v[1]
    return rate


def measure(p, h, lam, b, n, steps, T):
    """Return the complex log change at T/4, T/2 and T from the rotated state.

    Both port sums must stay nonzero. Phase tracking assumes a change of
    less than pi per full step in the phase of their ratio.
    """
    if steps <= 0 or steps % 4:
        raise ValueError("steps must be a positive multiple of four")
    center = 8 * n
    x = np.arange(-center, center) / n
    a = np.sin(0.85)
    wave = a / np.cosh(a * x - 0.425j)
    c = np.array([1 - p - 1j * h, p + 1j * h])[:, None]
    u, v = c * wave, c * wave.conj()
    cb, sb = np.cos(b), np.sin(b)
    state = np.stack((cb * u + sb * v, cb * v - sb * u))

    dt = T / steps
    ratio = np.empty(steps + 1, dtype=complex)
    for j in range(steps + 1):
        u_port, v_port = state[:, :, center].sum(axis=1)
        ratio[j] = u_port / v_port
        if j == steps:
            break
        k1 = _rate(state, n, lam)
        k2 = _rate(state + (dt / 2) * k1, n, lam)
        k3 = _rate(state + (dt / 2) * k2, n, lam)
        k4 = _rate(state + dt * k3, n, lam)
        state += (dt / 6) * (k1 + 2 * k2 + 2 * k3 + k4)

    change = np.log(ratio / ratio[0])
    change.imag = np.unwrap(change.imag)
    return change[[steps // 4, steps // 2, steps]]
