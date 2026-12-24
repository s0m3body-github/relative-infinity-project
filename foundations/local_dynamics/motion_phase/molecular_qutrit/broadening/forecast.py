"""Average the actual driven populations over conditional molecular detunings."""

from statistics import mean
import numpy as np
from ..records import STATES, calibrated, components, folder
from .pulses import A, B, PLAIN, PREP, propagate
from .thermal import kernel, profiles


def inputs():
    rows = calibrated()
    states = []
    for s in STATES:
        q = {k: mean(v) for k, v in rows[folder(s, "initial")].items()}
        p, z = components(q, "initial")
        matrix = np.diag(np.array(p, dtype=float)).astype(complex)
        for (i, j), v in z.items():
            matrix[i, j] = complex(*v)
            matrix[j, i] = matrix[i, j].conjugate()
        states.append(matrix)
    return np.array(states)


def ensemble(active, width, center, r, mode, origin, grid=(481, 181)):
    """Conditional Gaussian law, integrated along the selected transition first."""
    if abs(r) > 1:
        raise ValueError("Invalid correlation")
    other = 1 - active
    x = (
        np.array([-center[active] / width[active]])
        if mode == "line"
        else np.linspace(-7, 7, grid[0])
    )
    d = center[active] + width[active] * x
    if mode == "line":
        d[:] = 0
    wx = np.exp(-x * x / 2)
    if mode in ("window", "central", "peak"):
        t = profiles()[active][0]
        if mode == "central":
            t = t[abs(t) <= 1.25]
        if mode == "peak":
            t = np.array([0.0])
        # Average a complex echo at the carrier. Use its thermal phase as reference.
        line = kernel(d) * np.exp(2j * np.pi * (t[:, None] - origin[active]) * d).mean(
            axis=0
        )
        wx = (wx * line / np.sum(wx * line)).real
    elif mode not in ("line", "ensemble"):
        raise ValueError("Unknown detection mode")
    y = np.array([0.0]) if abs(r) == 1 else np.linspace(-7, 7, grid[1])
    other_d = center[other] + width[other] * (r * x[:, None] + np.sqrt(1 - r * r) * y)
    d = np.broadcast_to(d[:, None], other_d.shape)
    wy = np.exp(-y * y / 2)
    probs = wx[:, None] * wy / (wx.sum() * wy.sum())
    return (
        (d.ravel(), other_d.ravel()) if active == 0 else (other_d.ravel(), d.ravel())
    ), probs.ravel()


def readout(deltas, weights, seq, active, spacing, clock, measured, extra=()):
    u = propagate(*deltas, seq + list(extra), spacing, clock)

    def populations(row):
        return np.einsum("ni,sij,nj->ns", row, measured, row.conj(), optimize=True).real

    shared = weights @ (populations(u[:, active, :]) - populations(u[:, active + 1, :]))
    prepared = []
    for state in STATES:
        start = propagate(*deltas, PREP[state], spacing, clock)[:, :, 0]

        def pop_at(j):
            return abs(np.einsum("ni,ni->n", u[:, j, :], start)) ** 2

        prepared.append(weights @ (pop_at(active) - pop_at(active + 1)))
    return np.array(
        [shared, prepared]
    )  # average input or detuning-resolved preparation


def predict(
    width, center, r, mode, origin, spacing=0.36, clock="center", grid=(481, 181)
):
    results = {}
    measured = inputs()
    for active, route, seq in ((1, "A", A), (0, "B", B)):
        delta, w = ensemble(active, width, center, r, mode, origin, grid)
        results[route] = readout(delta, w, seq, active, spacing, clock, measured)
    return results


def observations():
    rows = calibrated()
    return {
        r: np.array([float(mean(rows[folder(s, r)][k])) for s in STATES])
        for r, k in (("A", "1122"), ("B", "0011"))
    }
