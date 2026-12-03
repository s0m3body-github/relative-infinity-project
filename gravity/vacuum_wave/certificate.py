"""Exact-rational short-wave stability audit on the alternating periodic subspace."""

from itertools import combinations

import numpy as np
from flint import fmpq
from flint import fmpq_mat as Mat

from .mesh import CROSS, PAIRS, SPATIAL, Patch, assemble, basis_rows


def matrix(rows):
    return Mat([[fmpq(str(x)) for x in row] for row in rows])


def pick(a, rows, cols):
    return Mat([[a[i, j] for j in cols] for i in rows])


def stack(*parts):
    return Mat([row for m in parts for row in m.table()])


def null(a):
    r, rank = a.rref()
    pivots = [next(j for j in range(a.ncols()) if r[i, j]) for i in range(rank)]
    free = sorted(set(range(a.ncols())) - set(pivots))
    v = Mat(a.ncols(), len(free))
    for k, j in enumerate(free):
        v[j, k] = 1
        for i, col in enumerate(pivots):
            v[col, k] = -r[i, j]
    return v


def exact_cells(patch, tilt, time_scale=1):
    """Yield the triangle-summed rational edge Hessian for each regular simplex."""
    basis = matrix(basis_rows(tilt))
    for k in range(4):
        basis[0, k] *= fmpq(str(time_scale))
    volume_factor = abs(basis.det())
    eta = matrix(np.diag([-1, 1, 1, 1]))
    metric = basis * eta * basis.transpose()
    bary = matrix([[-1] * 4] + np.eye(4, dtype=int).tolist())
    dg = []
    for a, b in PAIRS:
        m = Mat(4, 4)
        if a == 0:
            for i in range(4):
                m[i, b - 1] += fmpq(1, 2)
                m[b - 1, i] += fmpq(1, 2)
        else:
            m[a - 1, b - 1] = m[b - 1, a - 1] = fmpq(-1, 2)
        dg.append(m)
    corners = np.vstack((np.zeros(4, dtype=int), np.eye(4, dtype=int)))
    minimum = None
    for cell in patch.cells.values():
        E = matrix(cell.vertices[1:])
        g = E * metric * E.transpose()
        assert g.det() == -(volume_factor**2)
        gi = g.inv()
        normal = bary * gi * bary.transpose()
        dn = [-bary * gi * d * gi * bary.transpose() for d in dg]
        block = Mat(10, 10)
        for size in (2, 3, 4):
            for face in combinations(range(5), size):
                f = matrix(corners[list(face[1:])] - corners[face[0]])
                det = abs((f * g * f.transpose()).det())
                assert det
                minimum = det if minimum is None else min(minimum, det)
        for i, j in PAIRS:
            tri = sorted(set(range(5)) - {i, j})
            f = matrix(corners[tri[1:]] - corners[tri[0]])
            inverse = (f * g * f.transpose()).inv()
            weight = Mat(
                10,
                1,
                [
                    sum((inverse * f * d * f.transpose())[k, k] for k in range(2))
                    for d in dg
                ],
            )
            numerator = Mat(
                1,
                10,
                [
                    d[i, j]
                    - normal[i, j]
                    / 2
                    * (d[i, i] / normal[i, i] + d[j, j] / normal[j, j])
                    for d in dn
                ],
            )
            block -= weight * numerator * volume_factor / 4
        assert block == block.transpose()
        yield cell, block, minimum


def exact_slab(patch, tilt, spatial_signs=(1, 1, -1), *, time_scale=1):
    """Assemble a rational slab with translation signs on the three spatial axes."""
    if len(spatial_signs) != 3 or any(v not in (-1, 1) for v in spatial_signs):
        raise ValueError("Each spatial translation must have sign +1 or -1.")
    slab = Mat(22, 22)
    for cell, block, minimum in exact_cells(patch, tilt, time_scale):
        phases = [
            int(
                np.prod([spatial_signs[k] for k in range(3) if cell.vertices[a, k + 1]])
            )
            for a, _ in PAIRS
        ]
        for i, j in np.ndindex(10, 10):
            slab[int(cell.slots[i]), int(cell.slots[j])] += (
                phases[i] * phases[j] * block[i, j]
            )
    return slab, minimum


def certify(tilt):
    patch = Patch(tilt)
    slab, minimum = exact_slab(patch, tilt)
    reference = assemble(patch, np.pi)
    assert np.max(abs(np.array(slab.table(), float) - reference)) < 1e-11
    G = Mat(22, 8)
    for i, (mask, top) in enumerate(
        [(m, 0) for m in SPATIAL + CROSS] + [(m, 1) for m in SPATIAL]
    ):
        vector = matrix([[(mask >> j) & 1 for j in range(4)]]) * matrix(
            basis_rows(tilt)
        )
        end = int(top or mask in CROSS)
        for k in range(4):
            v = 2 * vector[0, k] * (-1 if k == 0 else 1)
            G[i, 4 * top + k] -= v
            G[i, 4 * end + k] += int((-1) ** ((mask >> 3) & 1)) * v
    C = pick(slab, range(7, 15), range(22))
    A = pick(slab, range(15), range(7, 22))
    V = pick(G, range(7, 22), range(4, 8))
    assert C.rank() == 8 and G.rank() == 8 and C * G == Mat(8, 8)
    assert A.rank() == 11 and V.rank() == 4 and A * V == Mat(15, 4)
    rhs = -pick(slab, range(15), range(7))
    top = pick(slab, range(15, 22), range(22))
    r = Mat(15, 22)
    for i, j in np.ndindex(15, 22):
        if j >= 15:
            r[i, j] += rhs[i, j - 15]
        if i < 7:
            r[i, j] -= top[i, j]
    U = Mat(7, 22)
    for i in range(7):
        U[i, i + 15] = 1
    solved = (A.transpose() * A + V * V.transpose()).solve(A.transpose() * r)
    T = stack(U, solved)
    Z = null(stack(C, G.transpose()))
    assert Z.ncols() == 6 and (A * solved - r) * Z == Mat(15, 6)
    Q = (Z.transpose() * Z).solve(Z.transpose() * T * Z)
    assert C * T * Z == Mat(8, 6) and Z.transpose() * T * G == Mat(6, 8)
    defect = T * Z - Z * Q
    assert G * (G.transpose() * G).solve(G.transpose() * defect) == defect
    # Alternating subspace. This spatial interval combination cancels vertex shifts.
    diagonal = Mat(1, 22)
    for mask, sign in ((14, 1), (10, -1), (12, -1), (8, 1)):
        diagonal[0, SPATIAL.index(mask)] = sign
    assert diagonal * G == Mat(1, 8)
    record = diagonal * Z
    observations = [record]
    for _ in range(5):
        observations.append(observations[-1] * Q)
    record_rank = stack(*observations).rank()
    assert record_rank == 6
    polynomial = Q.charpoly()
    coeff = polynomial.coeffs()
    assert coeff == coeff[::-1]
    # Reciprocal pairs map to y = lambda + 1/lambda. Nonreal y implies off-circle roots.
    a, b, c = coeff[5], coeff[4] - 3, coeff[3] - 2 * coeff[5]
    disc = a * a * b * b - 4 * b**3 - 4 * a**3 * c - 27 * c * c + 18 * a * b * c
    if tilt == -1:
        assert disc < 0
    if tilt == 1:
        low, high = fmpq(224, 100), fmpq(225, 100)
        assert polynomial(low) * polynomial(high) < 0
    return {
        "tilt": tilt,
        "minimum_face_determinant": str(minimum),
        "march_rank": A.rank(),
        "physical_dimension": Z.ncols(),
        "six_diagonal_records_rank": record_rank,
        "reciprocal_cubic_discriminant": str(disc),
        "charpoly_ascending": [str(x) for x in polynomial.coeffs()],
        "certified_real_growing_root": ["2.24", "2.25"] if tilt == 1 else None,
    }


if __name__ == "__main__":
    for sign in (1, -1):
        print(certify(sign))
