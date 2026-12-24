"""An exact obstruction to using a stationary inverse bound on the light cone."""

from fractions import Fraction

from flint import fmpq as Q
from flint import fmpq_mat as Mat

from gravity.budget_exchange.field import MASKS
from gravity.spatial_cell_test.cell import BOUNDARY, VERTICES, twice_weight
from gravity.spatial_cell_test.exact import stencil
from gravity.vacuum_wave.certificate import pick
from gravity.vacuum_wave.mesh import CROSS, SPATIAL


def witness(tilt):
    # Laurent variable z. Time shift z^-1 and longitudinal spatial shift z^4.
    coef = stencil(tilt, Fraction(1, 2))

    def lift_terms(row, m):
        t = -int(row >= 15)
        if m != 14:
            return [(MASKS.index(m), t, Q(1))]
        return [
            (
                MASKS.index(2 * (b - a)),
                t + 4 * int(VERTICES[a, 2]),
                Q(twice_weight(a, b), 2),
            )
            for a, b in BOUNDARY
            if twice_weight(a, b)
        ]

    lifts = [lift_terms(i, m) for i, m in enumerate(SPATIAL + CROSS + SPATIAL)]
    terms = {}
    for (i, j, offset), v in coef.items():
        for a, pi, wi in lifts[i]:
            for b, pj, wj in lifts[j]:
                n = 4 * int(offset[2]) + pj - pi
                if n not in terms:
                    terms[n] = Mat(14, 14)
                terms[n][a, b] += v * wi * wj
    kept = [i for i, m in enumerate(MASKS) if m not in (8, 9, 10, 12)]
    # A physical rational circle point z=(255+32i)/257. i²=-1.
    re, im = Q(255, 257), Q(32, 257)
    assert re * re + im * im == 1
    z = Mat([[re, -im], [im, re]])
    realified = Mat(20, 20)
    eye = Mat([[1, 0], [0, 1]])
    for n, block in terms.items():
        w = (z**n if n >= 0 else z.transpose() ** (-n)) if n else eye
        small = pick(block, kept, kept)
        for i in range(10):
            for j in range(10):
                for a in range(2):
                    for b in range(2):
                        realified[2 * i + a, 2 * j + b] += small[i, j] * w[a, b]
    assert realified == realified.transpose() and realified.rank() == 20
    return {
        "tilt": tilt,
        "z_real": str(re),
        "z_imag": str(im),
        "realified_minor_rank": 20,
        "rows_complex": 10,
        "min_laurent_power": min(terms),
        "max_laurent_power": max(terms),
    }
