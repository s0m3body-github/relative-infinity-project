"""Laurent polynomials of the existing 14-variable flat-cube weak action."""

from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as F
from flint import fmpq as Q
import numpy as np
from gravity.spatial_cell_test.cell import BOUNDARY, VERTICES, twice_weight
from gravity.spatial_cell_test.exact import stencil
from gravity.vacuum_wave.mesh import basis_rows, SPATIAL, CROSS
from gravity.budget_exchange.field import MASKS

GAUGE_MASKS = (8, 9, 10, 12)
KEPT = [i for i, m in enumerate(MASKS) if m not in GAUGE_MASKS]


def lifts():
    """Spatial translations followed by the time translation."""
    table = []
    for i, mask in enumerate(SPATIAL + CROSS + SPATIAL):
        t = int(i >= 15)
        if mask != 14:
            table.append([(MASKS.index(mask), (0, 0, 0, t), Q(1))])
        else:
            table.append(
                [
                    (
                        MASKS.index(2 * (b - a)),
                        tuple(map(int, VERTICES[a])) + (t,),
                        Q(twice_weight(a, b), 2),
                    )
                    for a, b in BOUNDARY
                    if twice_weight(a, b)
                ]
            )
    return table


@lru_cache(maxsize=2)
def symbol(tilt):
    result = defaultdict(Q)
    lift = lifts()
    for (i, j, displacement), value in stencil(tilt, F(1, 2)).items():
        offset = tuple(map(int, displacement)) + (0,)
        for a, p, u in lift[i]:
            for b, q, v in lift[j]:
                k = tuple(e + r - s for e, r, s in zip(offset, q, p))
                result[a, b, k] += u * v * value
    out = {key: v for key, v in result.items() if v}
    assert all(out[b, a, tuple(-j for j in k)] == v for (a, b, k), v in out.items())
    return out


def edge_gauge(tilt):
    basis = basis_rows(tilt)
    basis[0] = [F(x) / 2 for x in basis[0]]
    out = []
    for m in MASKS:
        bits = tuple((m >> j) & 1 for j in range(4))
        v = [
            2
            * (-1 if c == 0 else 1)
            * sum(Q(str(b[c])) * s for s, b in zip(bits, basis))
            for c in range(4)
        ]
        out.append((bits[1:] + bits[:1], v))
    return out


def verify_gauge(terms, tilt):
    g = edge_gauge(tilt)
    prod = defaultdict(Q)
    for (a, b, k), v in terms.items():
        shift, vec = g[b]
        plus = tuple(e + s for e, s in zip(k, shift))
        for c, x in enumerate(vec):
            prod[a, c, plus] += v * x
            prod[a, c, k] -= v * x
    return not any(prod.values())


@lru_cache(maxsize=2)
def arrays(tilt):
    table = {}
    for (i, j, k), v in symbol(tilt).items():
        if k not in table:
            table[k] = np.zeros((14, 14))
        table[k][i, j] = float(v)
    return np.array(list(table)), np.array(list(table.values()))


def evaluate(tilt, angles):
    power, mat = arrays(tilt)
    return np.einsum("k,kij->ij", np.exp(1j * (power @ np.array(angles))), mat)
