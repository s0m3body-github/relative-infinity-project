"""Eliminate the complex outgoing boundary using a real symmetric factorization.

The temporary complex matrix is consumed, as in the direct solver. All
imaginary entries are retained, including the off-diagonal surface feedback.
"""

import numpy as np
from scipy.linalg.lapack import dsysv, dsysv_lwork


def solve(inner, rhs):
    n = len(inner)
    if (
        inner.shape != (n, n)
        or inner.dtype != np.complex128
        or not inner.flags.f_contiguous
    ):
        raise ValueError("Expected disposable Fortran complex interior")
    if rhs.ndim != 2 or len(rhs) != n:
        raise ValueError("Expected incident and pair columns")
    columns = np.flatnonzero(np.any(inner.imag, axis=0))
    rows = np.flatnonzero(np.any(inner.imag, axis=1))
    idx = np.union1d(columns, rows)
    feedback = 1j * inner.imag[np.ix_(idx, idx)]
    m = rhs.shape[1]
    y = np.zeros((n, 2 * m + len(idx)), order="F")
    y[:, :m] = rhs.real
    y[:, m : 2 * m] = rhs.imag
    y[idx, 2 * m + np.arange(len(idx))] = 1.0
    # Each packed real column ends before the next unread complex column.
    real = inner.ravel(order="K").view(np.float64)[: n * n].reshape((n, n), order="F")
    for start in range(0, n, 128):
        p = slice(start, start + 128)
        real[:, p] = inner.real[:, p].copy(order="F")
    work, info = dsysv_lwork(n, lower=1)
    if info:
        raise ArithmeticError(info)
    _, _, z, info = dsysv(
        real, y, lower=1, lwork=int(work), overwrite_a=1, overwrite_b=1
    )
    if info:
        raise ArithmeticError(("Singular real interior", info))
    x = z[:, :m] + 1j * z[:, m : 2 * m]
    if len(idx):
        v = z[:, 2 * m :]
        # x = R^-1 b - R^-1 U F U^T x, with U selecting the surface.
        c = np.linalg.solve(np.eye(len(idx)) + feedback @ v[idx], feedback @ x[idx])
        x -= v.real @ c.real + 1j * (v.real @ c.imag)
    if not np.isfinite(x).all():
        raise ArithmeticError("Nonfinite outgoing solution")
    return x
