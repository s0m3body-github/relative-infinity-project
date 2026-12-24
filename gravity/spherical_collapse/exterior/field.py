"""Time-dependent spherical curvature and comoving flux on both unrestricted edge stencils."""

import argparse
import json
from pathlib import Path

from flint import fmpq_mat as Mat

from gravity.orbits.mercury.field_limit import (
    BIVECTORS,
    CURVATURE,
    METRIC,
    curvature_operators,
)
from gravity.spherical_collapse.field import dust_load
from gravity.vacuum_wave.certificate import pick


def dynamic_patch(tilt):
    volume, metric, uniform, curvature = curvature_operators(tilt)
    # Columns are R0101, H00/R, H01/R, H11/R, R2323, H = Hessian of areal radius.
    spherical = Mat(len(CURVATURE), 5)

    def entry(a, b, column, value):
        pair = tuple(sorted((BIVECTORS.index(a), BIVECTORS.index(b))))
        spherical[CURVATURE.index(pair), column] = value

    entry((0, 1), (0, 1), 0, 1)
    entry((2, 3), (2, 3), 4, 1)
    for angle in (2, 3):
        entry((0, angle), (0, angle), 1, -1)
        entry((0, angle), (1, angle), 2, -1)
        entry((1, angle), (1, angle), 3, -1)
    raw = curvature * spherical
    projected = (-2 / volume) * metric.transpose() * raw
    rows = pick(
        projected, [METRIC.index(k) for k in ((0, 0), (0, 1), (1, 1), (2, 2))], range(5)
    )
    for j in range(5):
        rows[1, j] /= -2  # unpack the contravariant mixed equation
    for i, (a, b) in enumerate(METRIC):
        if (a, b) == (3, 3):
            assert all(projected[i, j] == rows[3, j] for j in range(5))
        elif a != b and (a, b) != (0, 1):
            assert all(projected[i, j] == 0 for j in range(5))
    assert all(v.denominator == 1 for v in rows.entries())
    density_and_weyl = Mat([[3, -2], [0, -1], [0, 0], [-3, 1], [0, 2]])
    assert rows * density_and_weyl == Mat([[6, 0], [0, 0], [0, 0], [0, 0]])
    residual = raw * density_and_weyl
    source = dust_load(tilt, volume)
    for i in range(15):
        residual[i, 0] -= source[i, 0]
    reduced, rank = uniform.rref()
    pivots = [next(j for j in range(15) if reduced[i, j]) for i in range(rank)]
    correction = -pick(uniform, pivots, pivots).inv() * pick(residual, pivots, range(2))
    assert residual + pick(uniform, range(15), pivots) * correction == Mat(15, 2)
    return {
        "tilt": tilt,
        "covariant_rows": [[int(v) for v in row] for row in rows.table()],
        "null_plus": [int(rows[0, j] + 2 * rows[1, j] + rows[2, j]) for j in range(5)],
        "null_minus": [int(rows[0, j] - 2 * rows[1, j] + rows[2, j]) for j in range(5)],
        "balanced_edges": 15,
        "corrected_dust_and_weyl_columns": 2,
        "raw_residual_rank": residual.rank(),
        "correction_edges": [i + 1 for i in pivots],
        "corrections": [[str(v) for v in row] for row in correction.table()],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    output = parser.parse_args().out
    report = json.dumps([dynamic_patch(t) for t in (1, -1)], indent=2) + "\n"
    if output:
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(report)
    print(report, end="")
