"""Weak-field state from the boundary lengths of each flat spatial cube."""

from itertools import combinations

import numpy as np
from scipy.linalg import block_diag, null_space

from gravity.vacuum_wave.evolution import svd_parts
from gravity.vacuum_wave.mesh import CROSS, ETA, PAIRS, SPATIAL

# Cube masks use x,y,z as the low three bits. Space-time masks have one extra low time bit.
VERTICES = np.array([[(i >> k) & 1 for k in range(3)] for i in range(8)])
BOUNDARY = [
    (i, j) for i, j in combinations(range(8), 2) if i & j == i and (i, j) != (0, 7)
]
KEEP = [i for i in range(22) if i not in (6, 21)]


def twice_weight(i, j):
    """Boundary stress for the body diagonal with coefficient -2."""
    direction = j - i
    if direction.bit_count() == 2:
        return 1
    return -int(i.bit_count() == 1)


def interpolation(phases):
    """Coefficients in the body diagonal variation for six boundary edge types."""
    result = [0] * 6
    for i, j in BOUNDARY:
        shift = (
            phases[0] ** int(VERTICES[i, 0])
            * phases[1] ** int(VERTICES[i, 1])
            * phases[2] ** int(VERTICES[i, 2])
        )
        result[SPATIAL.index(2 * (j - i))] += twice_weight(i, j) * shift
    return [v / 2 for v in result]


def full_operator(patch, phases):
    slab = np.zeros((22, 22), complex)
    for cell in patch.cells.values():
        factors = np.prod(
            np.asarray(phases) ** cell.vertices[[a for a, _ in PAIRS], 1:], axis=1
        )
        block = cell.block * factors.conj()[:, None] * factors[None, :]
        np.add.at(slab, (cell.slots[:, None], cell.slots[None, :]), block)
    return slab


def displacements(patch, phases):
    rows = []
    for m, top in [(m, 0) for m in SPATIAL + CROSS] + [(m, 1) for m in SPATIAL]:
        factor = np.prod([phases[i] for i in range(3) if m & (2 << i)])
        row = np.zeros((2, 4), complex)
        direction = 2 * patch.delta(m) @ ETA
        row[top] -= direction
        row[int(top or m in CROSS)] += factor * direction
        rows.append(row.ravel())
    return np.array(rows)


class CellAdvance:
    def __init__(self, patch, angles, *, flat=True):
        phases = np.exp(1j * np.asarray(angles))
        spatial = np.vstack((np.eye(6), interpolation(phases)))
        self.lift = block_diag(spatial, np.eye(8), spatial) if flat else np.eye(22)
        m = 6 if flat else 7
        self.bottom = m
        top = m + 8
        self.top = top
        size = 2 * m + 8
        full = full_operator(patch, phases)
        self.slab = self.lift.conj().T @ full @ self.lift
        all_gauge = displacements(patch, phases)
        gauge = all_gauge[KEEP] if flat else all_gauge
        assert np.max(abs(self.lift @ gauge - all_gauge)) < 1e-11
        # Solve in the reduced variables, after varying the pulled-back action.
        C = self.slab[m:top]
        A = self.slab[:top, m:]
        u, s, vh, rank = svd_parts(A)
        assert rank == top - 4 and np.linalg.matrix_rank(C) == 8
        inverse = (vh[:rank].conj().T / s[:rank]) @ u[:, :rank].conj().T
        rhs = np.zeros((top, size), complex)
        rhs[:m] -= self.slab[top:]
        rhs[:, top:] -= self.slab[:top, :m]
        self.advance = np.zeros((size, size), complex)
        self.advance[:m, top:] = np.eye(m)
        self.advance[m:] = inverse @ rhs
        self.allowed = null_space(C, rcond=1e-11)
        z = null_space(np.vstack((C, gauge.conj().T)), rcond=1e-11)
        assert z.shape == (size, size - 16)
        assert (
            max(
                np.max(abs((A @ self.advance[m:] - rhs) @ self.allowed)),
                np.max(abs(C @ self.advance @ self.allowed)),
                np.max(abs(z.conj().T @ self.advance @ gauge)),
            )
            < 1e-9
        )
        self.quotient = z.conj().T @ self.advance @ z

    def initial(self, full_initial):
        # Use the same distance in the original 22 measured intervals as the reference.
        lifted = self.lift @ self.allowed
        coeff = np.linalg.lstsq(lifted, full_initial, rcond=1e-11)[0]
        return self.allowed @ coeff

    def march(self, raw, count):
        state = self.initial(raw)
        change = np.linalg.norm(self.lift @ state - raw) / np.linalg.norm(raw)
        full_states = []
        max_residual = 0.0
        for _ in range(count):
            full_states.append(self.lift @ state)
            after = self.advance @ state
            residual = np.r_[
                self.slab[self.bottom : self.top] @ state,
                self.slab[self.top :] @ state + self.slab[: self.bottom] @ after,
            ]
            max_residual = max(max_residual, np.max(abs(residual)))
            state = after
        return full_states, change, max_residual
