"""A past-only start and a constrained slab march for one transverse Fourier mode."""

import numpy as np

from .mesh import CROSS, ETA, SPATIAL, assemble


def svd_parts(matrix):
    u, s, vh = np.linalg.svd(matrix, full_matrices=False)
    rank = np.count_nonzero(s > s[0] * 1.0e-11)
    return u, s, vh, rank


def initial_data(patch, n, polarization):
    # Exactly integrated linear metric perturbation along unperturbed incident edges.
    theta = 2 * np.pi / n
    records = []
    for mask, t0 in [(m, 0) for m in SPATIAL + CROSS] + [
        (m, patch.input_basis[0, 0]) for m in SPATIAL
    ]:
        t, x, y, z = np.linalg.solve(patch.frame, patch.delta(mask))
        phase = theta * (z - t)
        amplitude = (x * x - y * y) if polarization == "plus" else 2 * x * y
        records.append(
            amplitude
            * np.exp(1j * (phase / 2 - theta * t0))
            * np.sinc(phase / (2 * np.pi))
        )
    return np.array(records)


def displacement_basis(patch, theta):
    rows = []
    for m, top in [(m, False) for m in SPATIAL + CROSS] + [(m, True) for m in SPATIAL]:
        start, end = int(top), int(top or m in CROSS)
        row = np.zeros((2, 4), complex)
        direction = 2 * patch.delta(m) @ ETA
        row[start] -= direction
        row[end] += np.exp(1j * theta * ((m >> 3) & 1)) * direction
        rows.append(row.ravel())
    return np.array(rows)


def inverse_slab_operator(slab):
    u, s, vh, rank = svd_parts(slab[:15, 7:])
    assert rank == 11
    return (vh[:rank].T.conj() / s[:rank]) @ u[:, :rank].T.conj(), s[0] / s[rank - 1]


def march(patch, n, pol, last, gauge=False):
    theta = 2 * np.pi / n
    slab = assemble(patch, theta)
    # All eight crossing-edge variations are interior to the first slab.
    raw = initial_data(patch, n, pol)
    _, _, vh, rank = svd_parts(slab[7:15])
    assert rank == 8
    active = vh[:rank]
    initial = raw - active.T.conj() @ (active @ raw)
    initial_error = np.linalg.norm(initial - raw) / np.linalg.norm(raw)
    strips = [initial]
    evolution = slab[:15, 7:]
    pinv, condition = inverse_slab_operator(slab)
    new_gauge = displacement_basis(patch, theta)[7:, 4:]
    # Minimum norm fixes the four flat vertex-displacement modes at the new slice.
    null_error = np.max(abs(evolution @ new_gauge))
    max_residual = np.max(abs(slab[7:15] @ initial))
    max_state = np.max(abs(initial))
    for step in range(1, last):
        before = strips[-1]
        bottom = before[15:]
        rhs = -slab[:15, :7] @ bottom
        rhs[:7] -= slab[15:] @ before
        out = pinv @ rhs
        if gauge:
            shift = np.array([0.03, -0.05, 0.09, 0.02]) * np.exp(0.42j * step)
            out += new_gauge @ shift
        err = np.max(abs(evolution @ out - rhs))
        max_residual = max(max_residual, err)
        current = np.r_[bottom, out]
        max_state = max(max_state, np.max(abs(current)))
        strips.append(current)
    return strips, {
        "condition": condition,
        "residual": max_residual,
        "initial_projection": initial_error,
        "null_error": null_error,
        "max_state": max_state,
    }
