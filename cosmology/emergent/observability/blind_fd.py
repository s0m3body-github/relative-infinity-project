"""Wave clocks from build/clock-observability-review.md and the grid brief.

The prescribed switch is instantaneous. Periodic continuation approximates
the line, assuming negligible tails near the seam for the chosen box and
duration. Compare boxes separately from mesh refinement. For smooth data
the interior stencil is eighth order and classical RK4 is fourth order.
"""

import numpy as np


def _rhs(fields, m, lam, h):
    """Return right time derivatives of both propagation directions."""
    # Each row wraps independently on the half-open interval.
    dx = np.zeros_like(fields)
    for k, weight in enumerate((4 / 5, -1 / 5, 4 / 105, -1 / 280), 1):
        dx += weight * (np.roll(fields, -k, axis=1)
                        - np.roll(fields, k, axis=1))
    dx /= h
    u, v = fields
    uu, vv = np.abs(fields)**2
    current_term = lam * (uu - vv)
    rate = dx
    rate[0] *= -1
    rate[0] += 1j * ((vv + current_term) * u - m * v)
    rate[1] += 1j * ((uu - current_term) * v - m * u)
    return rate


def _read(fields, rate, x, h, calibration):
    """Use the whole grid for charge and the signed first moment."""
    rho = np.sum(np.abs(fields)**2, axis=0)
    total = np.sum(rho, dtype=np.longdouble)
    moment = np.sum(x * rho, dtype=np.longdouble)
    center = x.size // 2
    port = fields[0, center] + fields[1, center]
    dport = rate[0, center] + rate[1, center]
    # Im(port'/port) avoids branch cuts. At exact cancellation y is lost.
    y = -np.imag(dport / port) / calibration if port != 0 else np.nan
    return {"X": float(moment / total), "y": y,
            "charge": float(h * total), "amplitude": abs(port)}


def solve(a, L, delta, lam, n, box):
    """Sample t = j/64 for j = 0,...,64 on [-box, box) with h = 1/n."""
    half = int(box * n)
    if n <= 0 or n % 16 or half != box * n or half < 5:
        raise ValueError("Grid must resolve the stencil, endpoints and sample times")
    h = 1 / n
    dt = h / 4
    steps = 4 * int(n)
    stride = steps // 64
    x = h * np.arange(-half, half)
    s = np.sin(a)
    calibration = np.cos(a)
    initial = s / np.cosh(s * x - 0.5j * a)
    fields = np.stack((initial, initial.conjugate()))
    m = 1 + delta * np.tanh(x / L)
    traces = {key: np.empty(65) for key in ("X", "y", "charge", "amplitude")}
    for step in range(steps + 1):
        # k1 uses the switched coefficient even for the first observation.
        k1 = _rhs(fields, m, lam, h)
        if step % stride == 0:
            obs = _read(fields, k1, x, h, calibration)
            for key, value in obs.items():
                traces[key][step // stride] = value
        if step == steps:
            break
        k2 = _rhs(fields + (dt / 2) * k1, m, lam, h)
        k3 = _rhs(fields + (dt / 2) * k2, m, lam, h)
        k4 = _rhs(fields + dt * k3, m, lam, h)
        fields += (dt / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
    return traces
