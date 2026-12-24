"""Separate freely specifiable incoming waves from coordinate shifts and extra lattice modes."""

import numpy as np
from scipy.linalg import null_space

from .evolution import displacement_basis, inverse_slab_operator
from .mesh import SPATIAL


def transition(slab):
    inverse, _ = inverse_slab_operator(slab)
    T = np.zeros((22, 22), complex)
    T[:7, 15:] = np.eye(7)
    T[7:] = -inverse[:, :7] @ slab[15:]
    T[7:, 15:] -= inverse @ slab[:15, :7]
    return T


def quotient(patch, slab, theta):
    G = displacement_basis(patch, theta)
    C = slab[7:15]
    assert np.linalg.matrix_rank(G) == 8 and np.max(abs(C @ G)) < 1e-10
    Z = null_space(np.vstack((C, G.T.conj())), rcond=1e-11)
    assert Z.shape == (22, 6)
    T = transition(slab)
    assert np.max(abs(C @ T @ Z)) < 1e-10
    assert np.max(abs(Z.T.conj() @ T @ G)) < 1e-10
    Q = Z.T.conj() @ T @ Z
    return T, Z, Q


def screen(patch, strip):
    hx, hy, hxy = (strip[SPATIAL.index(m)] for m in (2, 4, 6))
    skew = patch.input_basis[2, 1]
    cross = (hxy - hx - hy) / 2 - skew * hx
    yy = hy - 2 * skew * cross - skew**2 * hx
    return np.array([(hx - yy) / 2, cross])


def incoming(patch, slab, theta, pol, last):
    T, Z, Q = quotient(patch, slab, theta)
    values, vecs = np.linalg.eig(Q)
    idx = np.flatnonzero((abs(abs(values) - 1) < 1.0e-8) & (np.angle(values) < 0))
    assert len(idx) == 2
    lam = values[idx]
    # Lift each quotient mode to a mode of the actual march, keeping shared slices compatible.
    G = displacement_basis(patch, theta)
    modes = []
    for j, e in zip(idx, lam):
        state = Z @ vecs[:, j]
        defect = T - e * np.eye(22)
        shift = np.linalg.lstsq(defect @ G, -defect @ state, rcond=1.0e-12)[0]
        state += G @ shift
        assert np.max(abs(defect @ state)) < 1.0e-8
        modes.append(state)
    M = np.column_stack(modes)
    readout = np.column_stack([screen(patch, v) for v in modes])
    weights = np.linalg.solve(readout, [1, 0] if pol == "plus" else [0, 1])
    strips = [M @ (weights * lam**j) for j in range(last)]
    return strips, lam, values, np.linalg.cond(readout)
