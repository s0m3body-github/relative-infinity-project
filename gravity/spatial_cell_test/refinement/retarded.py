"""Advance the prepared stationary two-body field through the last return."""

from fractions import Fraction
from math import ceil, pi
import numpy as np
from gravity.spatial_cell_test.cell import CellAdvance
from gravity.vacuum_wave.mesh import Patch
from .symbol import MASKS, edge_gauge, evaluate


def propagate(tilt, cells, loads, kappa, duration):
    patch = Patch(tilt, time_scale=Fraction(1, 2))
    directions = edge_gauge(tilt)
    fixed = [MASKS.index(m) - 6 for m in (3, 5, 9, 15)]
    free = [j for j in range(14) if j not in fixed]
    nsteps = ceil(duration * cells / kappa) + 1
    final = {}
    drift = residual = 0.0
    for n, source in loads.items():
        angles = 2 * pi * np.array(n) / cells
        gauge = np.array(
            [
                [float(v) * (np.exp(1j * angles @ p[:3]) - 1) for v in cov]
                for p, cov in directions
            ]
        )
        S = evaluate(tilt, [*angles, 0])
        f = np.zeros(14, complex)
        f[MASKS.index(1)] = source
        initial = np.linalg.solve(S + gauge @ gauge.conj().T, f)
        state = np.r_[initial, initial[:6]]
        step = CellAdvance(patch, angles)
        slab = step.slab
        A = slab[:14, 6:]
        inverse = np.linalg.pinv(A[:, free], rcond=1e-12)
        # Affine gauge conditions on four slant edges of the new slab. The pure
        # time edge that supplies the stationary clock potential stays free.
        fixed_values = initial[6:][fixed]
        for _ in range(nsteps):
            rhs = f - slab[:14, :6] @ state[14:]
            rhs[:6] -= slab[14:] @ state
            new = np.empty(14, complex)
            new[fixed] = fixed_values
            new[free] = inverse @ (rhs - A[:, fixed] @ fixed_values)
            residual = max(residual, float(np.max(abs(A @ new - rhs))))
            state = np.r_[state[14:], new]
            drift = max(drift, abs(state[MASKS.index(1)] - initial[MASKS.index(1)]))
        final[n] = -state[MASKS.index(1)] / (2 * kappa**2)
    return final, dict(
        slabs_to_return=nsteps,
        retarded_lapse_drift=float(drift),
        retarded_constraint_and_join=residual,
    )
