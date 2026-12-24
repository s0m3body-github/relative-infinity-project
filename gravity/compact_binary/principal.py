"""Exact homogeneous two-derivative response on all wave covectors and all strains."""

import argparse
import json
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from pathlib import Path

from flint import fmpq as Q
from flint import fmpq_mat as Mat

from gravity.budget_exchange.field import MASKS
from gravity.spatial_cell_test.cell import BOUNDARY, VERTICES, twice_weight
from gravity.spatial_cell_test.exact import pivots, stencil
from gravity.vacuum_wave.certificate import matrix
from gravity.vacuum_wave.mesh import CROSS, SPATIAL, basis_rows

from .light_cone import witness
from .process import check

PAIRS = list(combinations_with_replacement(range(4), 2))
ETA = Mat(
    4, 4, [-1 if i == j == 0 else int(i == j) for i in range(4) for j in range(4)]
)
HERE = Path(__file__).resolve().parent


def moments_add(blocks, i, j, phase, weight):
    blocks[0][i, j] += weight
    blocks[1][i, j] += weight * phase
    blocks[2][i, j] += weight * phase * phase / 2


def jet(coeff, logical):
    slab = [Mat(22, 22) for _ in range(3)]
    for (i, j, offset), v in coeff.items():
        phase = sum(int(x) * logical[a + 1, 0] for a, x in enumerate(offset))
        moments_add(slab, i, j, phase, v)
    lift = [Mat(22, 14) for _ in range(3)]
    for j, m in enumerate(SPATIAL + CROSS + SPATIAL):
        time = logical[0, 0] if j >= 15 else 0
        if m != 14:
            moments_add(lift, j, MASKS.index(m), time, Q(1))
        else:
            for a, b in BOUNDARY:
                phase = time + sum(
                    int(x) * logical[i + 1, 0] for i, x in enumerate(VERTICES[a])
                )
                moments_add(
                    lift, j, MASKS.index(2 * (b - a)), phase, Q(twice_weight(a, b), 2)
                )
    return [
        sum(
            (
                (-1) ** i * lift[i].transpose() * slab[j] * lift[n - i - j]
                for i in range(n + 1)
                for j in range(n - i + 1)
            ),
            Mat(14, 14),
        )
        for n in range(3)
    ]


def einstein(k):
    result = Mat(10, 10)
    up = ETA * k
    kk = (k.transpose() * up)[0, 0]
    for col, (i, j) in enumerate(PAIRS):
        h = Mat(4, 4)
        h[i, j] = h[j, i] = 1
        tr = sum(ETA[a, a] * h[a, a] for a in range(4))
        v = h * up
        g = (
            k * v.transpose()
            + v * k.transpose()
            - kk * h
            - tr * k * k.transpose()
            - ETA * ((up.transpose() * v)[0, 0] - kk * tr)
        ) / 2
        g = ETA * g * ETA
        for row, (a, b) in enumerate(PAIRS):
            result[row, col] = g[a, b] * (1 if a == b else 2)
    return result


def audit(tilt):
    basis = matrix(basis_rows(tilt))
    for j in range(4):
        basis[0, j] /= 2
    volume = abs(basis.det())
    coeff = stencil(tilt, Fraction(1, 2))
    metric = Mat(14, 10)
    for i, m in enumerate(MASKS):
        d = Mat(1, 4, [(m >> j) & 1 for j in range(4)]) * basis
        for col, (a, b) in enumerate(PAIRS):
            metric[i, col] = d[0, a] * d[0, b] * (1 if a == b else 2)
    rows = pivots(metric.transpose())
    assert len(rows) == 10
    others = [i for i in range(14) if i not in rows]
    extra = Mat(14, 4)
    for j, i in enumerate(others):
        extra[i, j] = 1
    directions = [[int(i == j) for i in range(4)] for j in range(4)]
    for a, b in combinations(range(4), 2):
        directions.append([int(i in (a, b)) for i in range(4)])
    for direction in directions:
        k = Mat(4, 1, direction)
        s0, s1, s2 = jet(coeff, basis * k)
        assert s0 == s0.transpose() and s1 == -s1.transpose() and s2 == s2.transpose()
        assert s0.rank() == 4 and s0 * metric == Mat(14, 10)
        assert metric.transpose() * s1 * metric == Mat(10, 10)
        block = extra.transpose() * s0 * extra
        induced = (
            metric.transpose()
            * (s2 - s1 * extra * block.inv() * extra.transpose() * s1)
            * metric
        )
        assert induced == -volume / 2 * einstein(k), (
            tilt,
            direction,
            str(induced[4, 4]),
            str(einstein(k)[4, 4]),
        )
    return {
        "tilt": tilt,
        "cell_volume": str(volume),
        "uniform_metric_modes": 10,
        "eliminated_rank": 4,
        "covectors_checked": directions,
        "entries_per_covector": 100,
        "normalization": str(-volume / 2),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "results")
    out = p.parse_args().out
    out.mkdir(parents=True, exist_ok=True)
    proof = [audit(t) for t in (1, -1)]

    for row in proof:
        row["continuum_null_ray"] = witness(row["tilt"])
    (out / "process.json").write_text(json.dumps(check(), indent=2) + "\n")
    (out / "principal.json").write_text(json.dumps(proof, indent=2) + "\n")
    print("Both spacetime symbols match on all 10 quadratic coefficients.")
