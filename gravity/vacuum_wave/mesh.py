"""Local flat-space Hessians of the Lorentzian Regge/Hajduch vacuum balances."""

# Logical axes (time, two screen directions, longitudinal direction) in Minkowski axes.
from fractions import Fraction as F
from itertools import combinations, permutations

import numpy as np


def basis_rows(tilt, cadence=F(1, 2)):
    if tilt not in (-1, 1):
        raise ValueError("Choose either spatial tilt, +1 or -1.")
    return [
        [cadence, F(tilt, 6), F(-1, 7), 0],
        [0, 1, 0, 0],
        [0, F(1, 4), 1, 0],
        [0, F(1, 7), F(1, 5), 1],
    ]


ETA = np.diag([-1, 1, 1, 1])
PAIRS = list(combinations(range(5), 2))
UNIT = np.eye(4, dtype=int)
BARY = np.vstack((-np.ones(4), np.eye(4)))
SPATIAL = list(range(2, 16, 2))
CROSS = list(range(1, 16, 2))


def edge_slot(start, end):
    mask = int((end - start) @ (2 ** np.arange(4)))
    if mask % 2:
        return 7 + CROSS.index(mask)
    return 15 * int(start[0]) + SPATIAL.index(mask)


def gram_derivatives():
    deriv = np.zeros((10, 4, 4))
    for j, (a, b) in enumerate(PAIRS):
        if a == 0:
            deriv[j, b - 1, :] += 0.5
            deriv[j, :, b - 1] += 0.5
        else:
            deriv[j, a - 1, b - 1] = deriv[j, b - 1, a - 1] = -0.5
    return deriv


DG = gram_derivatives()


def simplex_balance(g):
    """Assemble the flat edge Jacobian of a single regular Lorentzian simplex."""
    gi = np.linalg.inv(g)
    normals = BARY @ gi @ BARY.T
    dn = -BARY @ gi @ DG @ gi @ BARY.T
    block = np.zeros((10, 10))
    corners = np.vstack((np.zeros(4), np.eye(4)))
    min_gram = np.inf
    assert np.count_nonzero(np.linalg.eigvalsh(g) < 0) == 1
    for size in (2, 3, 4):
        for face in combinations(range(5), size):
            f = corners[list(face[1:])] - corners[face[0]]
            min_gram = min(min_gram, abs(np.linalg.det(f @ g @ f.T)))
    assert min_gram > 1.0e-8
    for i, j in PAIRS:
        tri = sorted(set(range(5)) - {i, j})
        f = corners[tri[1:]] - corners[tri[0]]
        dlog = np.einsum("ab,kba->k", np.linalg.inv(f @ g @ f.T), f @ DG @ f.T)
        angle = dn[:, i, j] - normals[i, j] / 2 * (
            dn[:, i, i] / normals[i, i] + dn[:, j, j] / normals[j, j]
        )
        block -= np.sqrt(abs(np.linalg.det(g))) / 4 * np.outer(dlog, angle)
    assert np.max(abs(block - block.T)) < 1.0e-10

    return block, min_gram


class Simplex:
    def __init__(self, order, metric):
        self.vertices = np.vstack(
            (np.zeros(4, dtype=int), UNIT[list(order)].cumsum(axis=0))
        )
        self.slots = np.array(
            [edge_slot(self.vertices[i], self.vertices[j]) for i, j in PAIRS]
        )
        self.z = np.array([self.vertices[i, 3] for i, j in PAIRS])
        E = self.vertices[1:]
        Einv = np.linalg.inv(E)
        self.metric_basis = Einv @ DG @ Einv.T
        g = E @ metric @ E.T
        self.block, _ = simplex_balance(g)


class Patch:
    def __init__(self, tilt, cadence=F(1, 2), frame=None, *, time_scale=1):
        self.frame = np.eye(4) if frame is None else np.asarray(frame)
        assert np.allclose(self.frame.T @ ETA @ self.frame, ETA)
        self.input_basis = np.array(basis_rows(tilt, cadence), dtype=float)
        self.input_basis[0] *= float(time_scale)
        self.basis = self.input_basis @ self.frame.T
        self.metric = self.basis @ ETA @ self.basis.T
        self.inverse_basis = np.linalg.inv(self.basis)
        self.inverse_metric = np.linalg.inv(self.metric)
        self.cells = {
            order: Simplex(order, self.metric) for order in permutations(range(4))
        }

    def delta(self, mask):
        return np.array([(mask >> i) & 1 for i in range(4)]) @ self.basis


def assemble(patch, theta):
    slab = np.zeros((22, 22), dtype=complex)
    for cell in patch.cells.values():
        phase = np.exp(1j * theta * cell.z)
        local = phase.conj()[:, None] * cell.block * phase[None, :]
        np.add.at(slab, (cell.slots[:, None], cell.slots[None, :]), local)
    assert np.max(abs(slab - slab.T.conj())) < 1.0e-10
    return slab
