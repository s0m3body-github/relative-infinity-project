"""One common pole with spin-dependent prompt terms. An inverse diagnostic."""

import numpy as np
from scipy.optimize import minimize
from . import approach_transfer as transfer

ANCHOR = 54.4
ENERGIES = (16.5, 54.0, 30.0, 50.0, 100.0)


def gains(e, v, power=0.0):
    # Convention exp(-i E t / hbar). Pole E0 - i Gamma is below the real axis.
    u, g = v[:2]
    if g <= 0:
        raise ValueError("A decaying response needs positive half-width")
    scale = (16.5 / e) ** power
    b = scale * (np.array(v[2:4]) + 1j * np.array(v[4:]))
    return b + (1 - b) * (u + 1j * g) / (e - ANCHOR + u + 1j * g)


def gradient(e, v, power=0.0):
    d = e - ANCHOR
    den = d + v[0] + 1j * v[1]
    scale = (16.5 / e) ** power
    b = scale * (np.array(v[2:4]) + 1j * np.array(v[4:]))
    t = (1 - b) * d / den**2
    return np.column_stack(
        [t, 1j * t, np.eye(2) * scale * d / den, np.eye(2) * 1j * scale * d / den]
    )


def panel(dz, e):
    q = np.vstack([transfer.quadratics(n, e, dz)[0] for n in (34, 36)])
    q = transfer.group(q, transfer.GROUPS["spin"])
    return q / np.max(abs(q), axis=1)[:, None]


def cuts(q, z):
    return q @ transfer.vector(z)


def slope(q, z, jac):
    return (q[:, 1::3] + 2 * q[:, 3::3] * z.real) @ jac.real + (
        q[:, 2::3] + 2 * q[:, 3::3] * z.imag
    ) @ jac.imag


def optimize(fun, x0, bounds):
    def constraints(x):
        return x[-1] - fun(x[:-1])[0]

    def jac(x):
        j = fun(x[:-1])[1]
        return np.column_stack([-j, np.ones(len(j))])

    x = np.r_[x0, max(fun(x0)[0])]
    res = minimize(
        lambda x: x[-1],
        x,
        jac=lambda x: np.eye(len(x))[-1],
        bounds=bounds + [(None, None)],
        method="SLSQP",
        constraints=[dict(type="ineq", fun=constraints, jac=jac)],
        options=dict(ftol=1.0e-11, maxiter=180),
    )
    return max(fun(res.x[:-1])[0]), res.x[:-1]


def free_fit(q):
    def objective(x):
        z = x[:2] + 1j * x[2:]
        return cuts(q, z), slope(q, z, np.hstack([np.eye(2), np.eye(2) * 1j]))

    return optimize(objective, np.zeros(4), [(None, None)] * 4)


def fit(panels, train, pole, power=0.0, floor=1.0e-4):
    def objective(v):
        y, j = [], []
        for e in train:
            z = gains(e, v, power)
            y.append(cuts(panels[e], z))
            j.append(slope(panels[e], z, gradient(e, v, power)))
        return np.concatenate(y), np.vstack(j)

    _, x = free_fit(panels[16.5])
    z = x[:2] + 1j * x[2:]
    b = z + (z - 1) * complex(*pole) / (16.5 - ANCHOR)
    return optimize(
        objective,
        np.r_[pole, b.real, b.imag],
        [(-20.0, 20.0), (floor, 20.0)] + [(-5.0, 5.0)] * 4,
    )


class Occupation:
    """A real, bounded occupancy interpolates two complex responses in the same column."""

    def __init__(self, z, power, width):
        if width <= 0:
            raise ValueError("Positive population half-width required")
        self.width = width
        self.power = power
        h = self.share(16.5)
        self.prompt = (np.asarray(z) - h) / (1 - h)

    def share(self, e):
        return 1 / (1 + ((e - ANCHOR) / self.width) ** 2)

    def __call__(self, e):
        h = self.share(e)
        return h + (1 - h) * self.prompt * (16.5 / e) ** self.power
