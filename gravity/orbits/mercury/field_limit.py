"""Leading local curvature response of the fifteen unrestricted four-dimensional edges."""

import argparse
import json
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from pathlib import Path

from flint import fmpq_mat as Mat

from gravity.vacuum_wave.certificate import exact_cells, matrix, null, pick
from gravity.vacuum_wave.mesh import PAIRS, Patch, basis_rows


BIVECTORS = list(combinations(range(4), 2))
CURVATURE = list(combinations_with_replacement(range(6), 2))
METRIC = list(combinations_with_replacement(range(4), 2))
SIGN = [-1, 1, 1, 1]


def gram_intervals(vertices, origin):
    """Coefficient of each curvature in the squared geodesic intervals in normal coordinates."""
    relative = [[vertices[a, k] - vertices[origin, k] for k in range(4)] for a in range(5)]
    result = Mat(10, len(CURVATURE))
    for row, (a, b) in enumerate(PAIRS):
        x, y = relative[a], relative[b]
        w = [x[i] * y[j] - x[j] * y[i] for i, j in BIVECTORS]
        for col, (i, j) in enumerate(CURVATURE):
            result[row, col] = -w[i] * w[j] * (1 if i == j else 2) / 3
    return result


def einstein_columns():
    """Independent Ricci contraction of the input algebraic curvature columns."""
    outputs = Mat(10, len(CURVATURE))
    for col, (p, q) in enumerate(CURVATURE):
        ric = Mat(4, 4)
        for i in range(4):
            for j in range(4):
                for k in range(4):
                    if k == i or k == j:
                        continue
                    u = BIVECTORS.index(tuple(sorted((k, i))))
                    v = BIVECTORS.index(tuple(sorted((k, j))))
                    if tuple(sorted((u, v))) == (p, q):
                        ric[i, j] += SIGN[k] * (1 if (k < i) == (k < j) else -1)
        trace = sum(SIGN[k] * ric[k, k] for k in range(4))
        for row, (i, j) in enumerate(METRIC):
            outputs[row, col] = (ric[i, j] - SIGN[i] * trace / 2 if i == j
                                 else 2 * SIGN[i] * SIGN[j] * ric[i, j])
    return outputs


def curvature_operators(tilt):
    """Local edge geometry, metric directions and curvature columns on one tilt."""
    scale = Fraction(1, 2)
    patch = Patch(tilt, time_scale=scale)
    basis = matrix(basis_rows(tilt))
    for k in range(4):
        basis[0, k] /= 2
    volume = abs(basis.det())
    metric = Mat(15, 10)
    for mask in range(1, 16):
        d = Mat(1, 4, [(mask >> j) & 1 for j in range(4)]) * basis
        for i, (a, b) in enumerate(METRIC):
            metric[mask-1, i] = d[0, a] * d[0, b] * (1 if a == b else 2)
    uniform, residual = Mat(15, 15), Mat(15, len(CURVATURE))
    for cell, block, _ in exact_cells(patch, tilt, scale):
        vertices = matrix(cell.vertices) * basis
        masks = [sum(int(x) << k for k, x in enumerate(cell.vertices[b] - cell.vertices[a]))
                 for a, b in PAIRS]
        coefficient = {a: block * gram_intervals(vertices, a) for a in range(4)}
        for row, (a, _) in enumerate(PAIRS):
            i = masks[row] - 1
            for col, m in enumerate(masks):
                uniform[i, m-1] += block[row, col]
            for col in range(len(CURVATURE)):
                residual[i, col] += coefficient[a][row, col]
    return volume, metric, uniform, residual


def audit(tilt):
    volume, metric, uniform, residual = curvature_operators(tilt)
    normalized = (-2 / volume) * metric.transpose() * residual
    assert normalized == einstein_columns()
    # All fifteen raw equations must be soluble, including their five non-metric components.
    assert uniform == uniform.transpose() and uniform * metric == Mat(15, 10)
    vacuum = null(normalized)
    raw = residual * vacuum
    reduced, rank = uniform.rref()
    free = [next(j for j in range(15) if reduced[i, j]) for i in range(rank)]
    block = pick(uniform, free, free)
    correction = -block.inv() * pick(raw, free, range(raw.ncols()))
    assert pick(uniform, range(15), free) * correction + raw == Mat(15, raw.ncols())
    spherical = Mat(len(CURVATURE), 4)
    for i, col in enumerate((0, 1, 1, 2, 2, 3)):
        spherical[CURVATURE.index((i, i)), col] = 1
    equations = pick(normalized * spherical, [METRIC.index((i, i)) for i in range(3)], range(4))
    kernel = null(equations)
    return dict(tilt=tilt, volume=str(volume), edge_types=15, uniform_rank=uniform.rank(),
                curvature_columns=len(CURVATURE), projected_rank=normalized.rank(),
                raw_vacuum_rank=raw.rank(), all_curvatures_match=True,
                all_corrected_vacuum_edges_vanish=True,
                spherical_equations=[[int(x) for x in row] for row in equations.table()],
                spherical_vacuum=[int(2 * kernel[i, 0]) for i in range(4)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    output = parser.parse_args().out
    result = json.dumps([audit(t) for t in (1, -1)], indent=2) + "\n"
    if output:
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(result)
    print(result, end="")
