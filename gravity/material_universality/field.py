"""Vertex displacement identity and a uniform bound on the four auxiliary edge strains."""

import argparse
import json
from collections import defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement
from pathlib import Path

from flint import fmpq as Q
from flint import fmpq_mat as Mat

from gravity.budget_exchange.field import MASKS
from gravity.compact_binary.principal import einstein
from gravity.spatial_cell_test.cell import BOUNDARY, VERTICES, twice_weight
from gravity.spatial_cell_test.exact import pivots, stencil
from gravity.vacuum_wave.certificate import matrix, null, pick
from gravity.vacuum_wave.mesh import CROSS, SPATIAL, basis_rows

BITS = [tuple((m >> a) & 1 for a in range(4)) for m in MASKS]
STRAINS = list(combinations_with_replacement(range(4), 2))


def pullback(tilt):
    """Assemble all coefficients of E* S E for four independent lattice translations."""
    lifts = []
    for row, mask in enumerate(SPATIAL + CROSS + SPATIAL):
        t = int(row >= len(SPATIAL) + len(CROSS))
        if mask == 14:
            lifts.append(
                [
                    (
                        MASKS.index(2 * (b - a)),
                        (t, *map(int, VERTICES[a])),
                        Q(twice_weight(a, b), 2),
                    )
                    for a, b in BOUNDARY
                    if twice_weight(a, b)
                ]
            )
        else:
            lifts.append([(MASKS.index(mask), (t, 0, 0, 0), Q(1))])
    entries = defaultdict(Q)
    for (i, j, offset), v in stencil(tilt, Fraction(1, 2)).items():
        shift = (0, *map(int, offset))
        for a, p, w in lifts[i]:
            for b, q, weight in lifts[j]:
                n = tuple(s + y - x for s, y, x in zip(shift, q, p, strict=True))
                entries[a, b, n] += v * w * weight
    return {key: v for key, v in entries.items() if v}


def certificate(tilt):
    basis = matrix(basis_rows(tilt))
    for j in range(4):
        basis[0, j] /= 2
    directions = matrix(BITS) * basis
    metric = Mat(
        [
            [
                directions[i, a] * directions[i, b] * (1 if a == b else 2)
                for a, b in STRAINS
            ]
            for i in range(len(MASKS))
        ]
    )
    entries = pullback(tilt)
    uniform = Mat(14, 14)
    ward = defaultdict(Q)
    for (i, j, n), v in entries.items():
        assert v == entries[j, i, tuple(-u for u in n)]
        uniform[i, j] += v
        end = tuple(a + b for a, b in zip(n, BITS[j], strict=True))
        for mu in range(4):
            load = 2 * v * directions[j, mu] * (-1 if mu == 0 else 1)
            ward[i, mu, end] += load
            ward[i, mu, n] -= load
    assert uniform * metric == Mat(14, 10)
    dependent = set(pivots(metric.transpose()))
    extra = [i for i in range(14) if i not in dependent]
    block = pick(uniform, extra, extra)
    inverse = block.inv()
    inverse_norm = max(sum(abs(v) for v in row) for row in inverse.table())
    # For |z_a|=1, |z^d-1| <= |d|_1 max_a |z_a-1| by telescoping.
    variation = {i: Q(0) for i in extra}
    for (i, j, n), v in entries.items():
        if i in variation and j in variation:
            variation[i] += abs(v) * sum(map(abs, n))
    lipschitz = max(variation.values())
    radius = Q(1)
    while 2 * radius * inverse_norm * lipschitz > 1:
        radius /= 2
    broken = sum(bool(v) for v in ward.values())
    assert (
        broken == 0 and uniform.rank() == 4 and metric.rank() == 10 and len(extra) == 4
    )
    return {
        "tilt": tilt,
        "stencil_terms": len(entries),
        "translation_offsets": len({k[2] for k in ward}),
        "ward_coefficients_tested": len(ward),
        "gauge_nonzero_coefficients": broken,
        "uniform_rank": uniform.rank(),
        "metric_nullity": 14 - uniform.rank(),
        "complement_masks": [MASKS[i] for i in extra],
        "inverse_norm": str(inverse_norm),
        "block_lipschitz": str(lipschitz),
        "phase_radius": str(radius),
        "neumann_product": str(radius * inverse_norm * lipschitz),
        "inverse_bound": str(inverse_norm / (1 - radius * inverse_norm * lipschitz)),
        "stationary_metric_rank": einstein(Mat(4, 1, [0, 1, 1, 0])).rank(),
        "null_metric_rank": einstein(Mat(4, 1, [1, 0, 0, 1])).rank(),
    }


def local_observer(tilt):
    """Test local observability of all affine metric jets and one vacuum curvature."""
    basis = matrix(basis_rows(tilt))
    for j in range(4):
        basis[0, j] /= 2
    points = (
        matrix([[(v >> j) & 1 for j in range(4)] for v in range(16)]) * basis
    ).table()
    edges = [
        (a, b)
        for a in range(16)
        for b in range(a + 1, 16)
        if a & b == a and b - a in MASKS
    ]
    displacement = Mat(len(edges), 64)
    tide = Mat(len(edges), 1)
    jets = Mat(len(edges), 50)
    chart = Mat(64, 50)
    # One constant and four linear profiles for each of the ten symmetric components.
    for pair, (a, b) in enumerate(STRAINS):
        for v, x in enumerate(points):
            hx = [
                (x[b] if i == a else Q(0)) + (x[a] if i == b and a != b else Q(0))
                for i in range(4)
            ]
            xhx = sum(xi * hi for xi, hi in zip(x, hx, strict=True))
            for i, hi in enumerate(hx):
                chart[4 * v + i, 5 * pair] = hi / 2
                for c in range(4):
                    chart[4 * v + i, 5 * pair + 1 + c] = hi * x[c] / 2 - (
                        xhx / 4 if i == c else Q(0)
                    )
    for row, (start, stop) in enumerate(edges):
        x, y = points[start], points[stop]
        d = [b - a for a, b in zip(x, y, strict=True)]
        for j in range(4):
            displacement[row, 4 * start + j] = -2 * d[j]
            displacement[row, 4 * stop + j] = 2 * d[j]
        for pair, (a, b) in enumerate(STRAINS):
            h = d[a] * d[b] * (1 if a == b else 2)
            jets[row, 5 * pair] = h
            for c in range(4):
                jets[row, 5 * pair + 1 + c] = h * (x[c] + y[c]) / 2
        # Integral on the straight edge of the static harmonic tide h=(x_1²-x_3²) I.
        squares = [(a * a + a * b + b * b) / 3 for a, b in zip(x, y, strict=True)]
        tide[row, 0] = sum(v * v for v in d) * (squares[1] - squares[3])
    mismatch = displacement * chart - jets
    observers = null(displacement.transpose())
    signals = observers.transpose() * tide
    visible = [i for i in range(observers.ncols()) if signals[i, 0]]
    best = min(
        visible, key=lambda i: sum(bool(observers[j, i]) for j in range(len(edges)))
    )
    weights = pick(observers, range(len(edges)), [best])
    weights /= next(v for v in weights.entries() if v)
    assert weights.transpose() * jets == Mat(
        1, 50
    ) and weights.transpose() * displacement == Mat(1, 64)
    return {
        "independent_edges": len(edges),
        "metric_jets": jets.ncols(),
        "finite_jet_mismatch": sum(bool(v) for v in mismatch.entries()),
        "displacement_rank": displacement.rank(),
        "tidal_augmented_rank": Mat(
            [row + [tide[j, 0]] for j, row in enumerate(displacement.table())]
        ).rank(),
        "vacuum_tidal_readout": str((weights.transpose() * tide)[0, 0]),
        "observable_weights": [
            [a, b, str(weights[i, 0])]
            for i, (a, b) in enumerate(edges)
            if weights[i, 0]
        ],
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    out = p.parse_args().out
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        json.dumps(
            [dict(certificate(t), local_observer=local_observer(t)) for t in (1, -1)],
            indent=2,
        )
        + "\n"
    )
