"""Coulomb eigenstates and transverse bond currents on an open cubic lattice."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh


def axis(n, h, half, odd):
    coord = (np.arange(2 * n) + 0.5 - n) * h if half else np.arange(-n, n + 1) * h
    kept = np.flatnonzero(coord > 0 if odd else coord >= 0)
    rows = []
    cols = []
    values = []
    for k, j in enumerate(kept):
        scale = 1 if coord[j] == 0 else 1 / np.sqrt(2)
        rows.append(j)
        cols.append(k)
        values.append(scale)
        if coord[j] != 0:
            rows.append(len(coord) - 1 - j)
            cols.append(k)
            values.append(-scale if odd else scale)
    parity = sparse.csr_matrix((values, (rows, cols)), shape=(len(coord), len(kept)))
    free = sparse.diags(
        [-np.ones(len(coord) - 1), 2 * np.ones(len(coord)), -np.ones(len(coord) - 1)],
        [-1, 0, 1],
    ) / (2 * h * h)
    return coord, kept, parity, (parity.T @ free @ parity).tocsr()


def states(n, h, half, odd, number):
    axes = [axis(n, h, half, False), axis(n, h, False, odd), axis(n, h, False, False)]
    x, y, z = np.ix_(*(coord[kept] for coord, kept, *_ in axes))
    radius = np.sqrt(x * x + y * y + z * z)
    v = -1 / np.where(radius == 0, 1, radius)
    v[radius == 0] = -(6 * np.arcsinh(1 / np.sqrt(2)) - np.pi / 2) / h
    tx, ty, tz = (a[-1] for a in axes)
    kinetic = sparse.kronsum(tz, sparse.kronsum(ty, tx, format="csr"), format="csr")
    matrix = kinetic + sparse.diags(v.ravel(), format="csr")
    # A deterministic positive starting state includes both radial levels.
    initial = np.exp(-radius / (2 if odd else 1)) * (y if odd else 1)
    energy, vec = eigsh(matrix, k=number, which="SA", v0=initial.ravel(), tol=2e-12)
    norms = [
        np.linalg.norm(matrix @ col - e * col)
        for e, col in zip(energy, vec.T, strict=True)
    ]
    waves = []
    for col in vec.T:
        wave = col.reshape(v.shape)
        for i, (_, _, p, _) in enumerate(axes):
            temp = np.moveaxis(wave, i, 0)
            expanded = (p @ temp.reshape(temp.shape[0], -1)).reshape(
                (p.shape[0], *temp.shape[1:])
            )
            wave = np.moveaxis(expanded, 0, i)
        waves.append(wave)
    return energy, waves, [a[0] for a in axes], max(norms)


def atom_run(h, extent, half):
    n = round(extent / h)
    se, (s, s2), (x, y, _), s_error = states(n, h, half, False, 2)
    pe, (p,), _, p_error = states(n, h, half, True, 1)
    dipole = np.einsum("ijk,j,ijk->", s, y, p)
    if dipole < 0:
        p = -p
        dipole = -dipole
    link = np.sum(
        s[:, :-1, :] * p[:, 1:, :] - s[:, 1:, :] * p[:, :-1, :], axis=(1, 2)
    ) / (2 * h)
    norm = link.sum()
    weights = link / norm
    # Origin for the staggered carrier is the first column. Half-offset symmetry cancels exactly.
    parity = (-1.0) ** np.arange(len(x))
    amplitude = parity @ weights
    density_s = np.einsum("ijk,ijk->j", s, s2)
    density_p = np.einsum("ijk,ijk->j", s, p)
    elastic = np.einsum("ijk,ijk->j", s, s)
    result = {
        "spacing_a": h,
        "half_shift_x": half,
        "half_extent_a": n * h,
        "s_energy": se[0],
        "s2_energy": se[1],
        "p_energy": pe[0],
        "eigen_residual": max(s_error, p_error),
        "dipole_a": dipole,
        "integrated_current": norm,
        "sum_current_minus_gap_dipole": norm - (pe[0] - se[0]) * dipole,
        "transverse_ka1": np.cos(x) @ weights,
        "staggered_amplitude": amplitude,
        "staggered_power": amplitude**2,
        "min_column_weight": min(weights),
        "longitudinal_p_ka1": (np.sin(y) @ density_p) ** 2,
        "longitudinal_s_ka1": (np.cos(y) @ density_s) ** 2,
    }
    return result, [
        (kind, j, value)
        for kind, coords, vals in (
            ("current_y_by_x", x, weights),
            ("charge_2s_y", y, density_s),
            ("charge_2p_y", y, density_p),
            ("charge_elastic_y", y, elastic),
        )
        for j, value in zip(coords, vals, strict=True)
    ]


def reproduce(out):
    out.mkdir(parents=True, exist_ok=True)
    with (
        (out / "coulomb_grid.csv").open("w", newline="") as fp,
        (out / "atomic_columns.csv").open("w", newline="") as wf,
    ):
        table = None
        columns = csv.writer(wf)
        columns.writerow(
            ["spacing_a", "extent_a", "shift_x", "observable", "coordinate_a", "weight"]
        )
        for h, extent in (
            (1.0, 16),
            (0.5, 16),
            (0.375, 18),
            (0.25, 12),
            (0.25, 18),
            (0.2, 18),
        ):
            for half in (False, True):
                result, weights = atom_run(h, extent, half)
                if table is None:
                    table = csv.DictWriter(fp, fieldnames=result)
                    table.writeheader()
                table.writerow(result)
                fp.flush()
                columns.writerows(
                    (h, extent, half, k, j, f"{v:.15g}") for k, j, v in weights
                )
                wf.flush()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    reproduce(p.parse_args().out)
