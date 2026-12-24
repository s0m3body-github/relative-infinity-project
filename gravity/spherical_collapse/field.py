"""Vary the proper-length action of a resolved homogeneous dust source in each simplex."""

import argparse
import json
from itertools import permutations
from pathlib import Path

from flint import fmpq_mat as Mat

from gravity.orbits.mercury.field_limit import (
    BIVECTORS,
    CURVATURE,
    METRIC,
    curvature_operators,
)
from gravity.vacuum_wave.certificate import matrix, pick
from gravity.vacuum_wave.mesh import PAIRS, basis_rows


def dust_load(tilt, volume):
    """Comoving proper-length variation for a unit cell with 8πρ = 6."""
    basis = matrix(basis_rows(tilt))
    for k in range(4):
        basis[0, k] /= 2
    source = Mat(15, 1)
    for order in permutations(range(4)):
        masks = [0]
        for axis in order:
            masks.append(masks[-1] | 1 << axis)
        vertices = (
            Mat([[(mask >> j) & 1 for j in range(4)] for mask in masks[1:]]) * basis
        )
        # A comoving particle has unit tangent (1,0,0,0) in physical axes.
        slopes = list((Mat([[1, 0, 0, 0]]) * vertices.inv()).entries())
        slopes.insert(0, -sum(slopes))
        for a, b in PAIRS:
            edge = masks[b] ^ masks[a]
            source[edge - 1, 0] += 3 * volume / 24 * slopes[a] * slopes[b]
    return source


def dust_patch(tilt):
    volume, metric, uniform, curvature = curvature_operators(tilt)
    source = dust_load(tilt, volume)
    projection = (-2 / volume) * metric.transpose()
    density = projection * source
    assert density == Mat([[6]] + [[0]] * 9)
    isotropic = Mat(len(CURVATURE), 2)
    for i, (a, _) in enumerate(BIVECTORS):
        isotropic[CURVATURE.index((i, i)), int(a != 0)] = 1
    rows = [METRIC.index((i, i)) for i in range(4)]
    field = projection * curvature * isotropic
    components = pick(field, rows[:2], [0, 1]).inv() * pick(density, rows[:2], [0])
    assert field * components == density
    residual = curvature * isotropic * components - source
    reduced, rank = uniform.rref()
    pivots = [next(j for j in range(15) if reduced[i, j]) for i in range(rank)]
    correction = -pick(uniform, pivots, pivots).inv() * pick(residual, pivots, [0])
    corrected = residual + pick(uniform, range(15), pivots) * correction
    return {
        "tilt": tilt,
        "cell_volume": str(volume),
        "projected_density": [int(density[i, 0]) for i in rows],
        "isotropic_curvatures": [int(v) for v in components.entries()],
        "correction_rank": rank,
        "raw_residual_nonzero": any(residual.entries()),
        "correction_edges": [j + 1 for j in pivots],
        "correction": [str(v) for v in correction.entries()],
        "all_15_balanced": corrected == Mat(15, 1),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    output = parser.parse_args().out
    data = json.dumps([dust_patch(t) for t in (1, -1)], indent=2) + "\n"
    if output:
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(data)
    print(data, end="")
