"""Stationary field with two matched internal cuts across a periodic box."""

from functools import lru_cache
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
from .symbol import arrays, edge_gauge, MASKS


@lru_cache(maxsize=2)
def shifts(tilt):
    powers, matrices = arrays(tilt)
    table = {}
    for p, A in zip(powers, matrices):
        k = tuple(p[:3])
        table.setdefault(k, np.zeros((14, 14)))[:] += A
    # GG* is a local gauge-fixing term. A time-edge stationary source is
    # orthogonal to its range, and the time-edge readout is gauge invariant.
    edges = edge_gauge(tilt)
    zero = np.zeros(3, dtype=int)
    for i, (p, v) in enumerate(edges):
        for j, (q, u) in enumerate(edges):
            weight = float(sum(a * b for a, b in zip(u, v)))
            for l, c in [
                (np.subtract(p[:3], q[:3]), 1),
                (p[:3], -1),
                (-np.array(q[:3]), -1),
                (zero, 1),
            ]:
                table.setdefault(tuple(l), np.zeros((14, 14)))[i, j] += weight * c
    return table


def interface_solve(A, rhs, cells, width, mean):
    interface = {
        j % cells for x in (cells // 4, 3 * cells // 4) for j in range(x, x + width)
    }
    left = list(range(cells // 4 + width, 3 * cells // 4))
    right = sorted(set(range(cells)) - interface - set(left))
    ids = lambda group: np.array(
        [14 * j + i for j in group for i in range(14)], dtype=int
    )
    trace = ids(sorted(interface))
    if mean:
        # The mean field is prescribed once for the whole torus.
        mean_rows = sparse.kron(
            np.ones((1, cells)) / cells, sparse.eye(14), format="csc"
        )
        A = sparse.bmat([[A, mean_rows.T], [mean_rows, None]], format="csc")
        trace = np.r_[trace, np.arange(cells * 14, cells * 14 + 14)]
        rhs = np.r_[rhs, np.zeros(14)]
    interiors = [ids(left), ids(right)]
    assert A[interiors[0]][:, interiors[1]].nnz == 0
    schur = A[trace][:, trace].toarray()
    b = rhs[trace].copy()
    solves = []
    for group in interiors:
        decomp = splu(A[group][:, group].tocsc())
        left_block = A[trace][:, group]
        response = decomp.solve(A[group][:, trace].toarray())
        particular = decomp.solve(rhs[group])
        schur -= left_block @ response
        b -= left_block @ particular
        solves.append((group, particular, response))
    result = np.empty_like(rhs)
    result[trace] = np.linalg.solve(schur, b)
    for group, particular, response in solves:
        result[group] = particular - response @ result[trace]
    residual = float(np.max(abs(A @ result - rhs)))
    return result[: cells * 14].reshape(cells, 14), residual


def solve(tilt, cells, loads):
    """Solve both subregions, then sum their tractions on their shared trace."""
    blocks = shifts(tilt)
    width = max(abs(k[0]) for k in blocks)
    site = np.arange(cells)
    records = {}
    worst = 0.0
    for ny in (-1, 0, 1):
        for nz in (-1, 0, 1):
            tangential = np.exp(2j * np.pi / cells)
            slices = {}
            for (dx, dy, dz), block in blocks.items():
                slices.setdefault(dx, np.zeros((14, 14), complex))[:] += (
                    tangential ** (ny * dy + nz * dz) * block
                )
            A = sum(
                sparse.kron(
                    sparse.coo_matrix(
                        (np.ones(cells), (site, (site + j) % cells)),
                        shape=(cells, cells),
                    ),
                    sparse.csr_matrix(block),
                    format="csc",
                )
                for j, block in slices.items()
            )
            A.eliminate_zeros()
            rhs = np.zeros((cells, 14), complex)
            for nx in (-1, 0, 1):
                n = (nx, ny, nz)
                if n in loads:
                    rhs[:, MASKS.index(1)] += (
                        np.exp(2j * np.pi * nx * site / cells) * loads[n]
                    )
            field, residual = interface_solve(
                A, rhs.ravel(), cells, width, ny == nz == 0
            )
            worst = max(worst, residual)
            hats = np.fft.fft(field[:, MASKS.index(1)]) / cells
            # Include unforced x harmonics in the reconstruction error check.
            for nx, v in enumerate(hats):
                nx = nx if nx <= cells // 2 else nx - cells
                records[nx, ny, nz] = v
    return records, worst
