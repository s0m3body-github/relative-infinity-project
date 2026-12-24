"""A reciprocal pair port and a lossless finite flight path, in atomic units."""

from itertools import product
from typing import NamedTuple

import numpy as np

from . import pattern_sweep as sw

C = sw.pe.C
HARTREE = sw.pe.HARTREE_EV
R = sw.pe.R


class Shape(NamedTuple):
    i: int
    neighbor: int
    branch: int
    angle: int

    @property
    def radius(self):
        return float(
            R[self.i] if not self.neighbor else (R[self.i] + R[self.i + 1]) / 2
        )


SHAPES = [
    Shape(i, adj, b, a)
    for adj, b, a in product((0, 1, -1), range(4), range(5))
    for i in range(len(R) - abs(adj))
]
SPEEDS = (1.0, 4.0, 16.0, 64.0, C / 4, C / 2, C, 2 * C)
LOOPS = list(product((1.0, np.pi), SPEEDS, (1, -1)))
SPINS = ((1, 1), (1, 0), (0, 1))


def factor(z, r):
    """Amplitude returning from a closed path, with the direct component included."""
    r = np.asarray(r)
    if np.any(~np.isfinite(r) | (r < 0) | (r > 1)):
        raise ValueError("Invalid prompt amplitude")
    return np.where(r == 1, 1.0, (r - z) / np.where(r == 1, 1.0, 1.0 - r * z))


def trace(incident, r, delay, sign):
    """Complex pulse history. The queue holds amplitudes still in flight."""
    if not 0 <= r <= 1 or delay < 1 or sign not in (-1, 1):
        raise ValueError("Invalid port")
    t = np.sqrt(1 - r * r)
    out = np.zeros(len(incident), complex)
    stored = np.zeros(len(incident))
    q = np.zeros(delay, complex)
    for k, a in enumerate(incident):
        b = -sign * q[k % delay]
        out[k] = r * a + t * b
        q[k % delay] = t * a - r * b
        stored[k] = np.vdot(q, q).real
    return out, stored


def phase(energy, radius, slow, geometry):
    """Round-trip phase, with no phase reversal included."""
    if (
        energy <= 0
        or radius <= 0
        or np.any(np.asarray(slow) < 1)
        or np.any(np.asarray(geometry) <= 0)
    ):
        raise ValueError("Invalid flight")
    return energy / HARTREE * (2 * geometry * radius) * slow / C


def port(shape, j):
    i, adj, b, a = shape
    radial = np.zeros(6)
    radial[i] = 1.0
    if adj:
        radial[i + 1] = adj
        radial /= np.sqrt(2)
    positions = np.array([[1.0, 0.0], [0.0, 1.0], [1, 1], [1, -1]])[b]
    ground = np.array([1.0, 0.0, 0.0])
    dipole = sw.pe.branch(j, "dipole")[0].copy()
    dipole /= np.linalg.norm(dipole)
    angular = (
        ground,
        dipole,
        ground + dipole,
        ground - dipole,
        np.array([0.0, dipole[2], -dipole[1]]),
    )[a]
    v = np.kron(np.kron(positions, radial), angular)
    return v / np.linalg.norm(v)


def projection(w, shape, j):
    """Project the bare incident column onto the emitted wave, for each spin."""
    o = w["outgoing"] @ port(shape, j)
    activity = (abs(o) ** 2).sum(axis=-1)
    dot = (o.conj() * w["start"]).sum(axis=-1)
    if np.max(abs(dot + o[:, 0])) > 1e-8:
        raise ArithmeticError("Nonreciprocal open port")
    valid = activity > 1e-20
    p = o * np.where(valid, dot / np.where(valid, activity, 1.0), 0.0)[:, None]
    return p, np.where(valid, activity / 8, 0.0)


def project(w, shape, j):
    return projection(w, shape, j)[0]
