"""Exact four-jet at the origin and regularity of the synchronous evolution chart."""

from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import factorial, prod, lcm
from flint import fmpq as Q, fmpq_mat as Mat
from .dispersion import physical_at, determinant, CTX
from .symbol import symbol, MASKS
from gravity.vacuum_wave.certificate import matrix, pick
from gravity.vacuum_wave.mesh import basis_rows


@lru_cache(maxsize=2)
def characteristic(tilt):
    samples = [Q(i) for i in (1, -1, 2, -2, 3)]
    vand = Mat([[w**j for j in range(-2, 3)] for w in samples])
    rows = [physical_at(tilt, w) for w in samples]
    keys = sorted(set().union(*rows))
    coeff = vand.solve(Mat([[r.get(k, 0) for k in keys] for r in rows]))
    return {
        (*k, i - 2): coeff[i, j]
        for j, k in enumerate(keys)
        for i in range(5)
        if coeff[i, j]
    }


def verify(tilt):
    c = characteristic(tilt)
    # Verify an unused temporal evaluation against independent elimination.
    sample = Q(4)
    check = defaultdict(Q)
    for k, v in c.items():
        check[k[:3]] += v * sample ** k[3]
    assert {k: v for k, v in check.items() if v} == physical_at(tilt, sample)
    basis = matrix(basis_rows(tilt))
    for j in range(4):
        basis[0, j] /= 2
    inv = basis.inv()
    metric = (
        inv.transpose()
        * Mat([[-1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])
        * inv
    )
    idx = (1, 2, 3, 0)
    square = defaultdict(Q)
    for i, j, k, l in product(range(4), repeat=4):
        ex = tuple((i, j, k, l).count(b) for b in range(4))
        square[ex] += metric[idx[i], idx[j]] * metric[idx[k], idx[l]]
    factor = None
    for ex in product(range(5), repeat=4):
        n = sum(ex)
        if n > 4:
            continue
        moment = sum(
            (v * prod(x**p for x, p in zip(k, ex)) for k, v in c.items()), Q(0)
        ) / prod(map(factorial, ex))
        if n < 4 or not square[ex]:
            assert not moment
        elif factor is None:
            factor = moment / square[ex]
        else:
            assert moment == factor * square[ex]
    assert factor > 0
    return dict(tilt=tilt, fourth_order_factor=str(factor), coefficients=len(c))


def auxiliary(tilt):
    keep = [MASKS.index(m) for m in (7, 11, 13, 15)]
    entries = defaultdict(dict)
    coeff = symbol(tilt)
    den = lcm(*(int(v.q) for v in coeff.values()))
    for (i, j, k), v in coeff.items():
        if i in keep and j in keep:
            assert k[-1] == 0
            entries[keep.index(i), keep.index(j)][tuple(a + 1 for a in k[:3])] = int(
                v * den
            )
    mat = [[CTX.from_dict(entries[i, j]) for j in range(4)] for i in range(4)]
    d = determinant(mat).to_dict()
    # Decoupled checker for the constant Fourier mode.
    old = symbol(tilt)
    full = Mat(14, 14)
    for (i, j, _), v in old.items():
        full[i, j] += v
    assert full.rank() == 4
    # In the synchronous chart the four diagonal-crossing variables eliminate.
    # Bound its determinant by the constant coefficient minus all others.
    centre = -int(d[(4, 4, 4)])
    tail = sum(abs(int(v)) for k, v in d.items() if k != (4, 4, 4))
    assert centre > tail
    return str(Q(centre - tail, den**4))


def homogeneous(tilt):
    mats = {j: Mat(14, 14) for j in (-1, 0, 1)}
    for (i, j, k), v in symbol(tilt).items():
        mats[k[3]][i, j] += v
    aux = [MASKS.index(m) for m in (7, 11, 13, 15)]
    inverse = pick(mats[0], aux, aux).inv()
    spatial = list(range(6))
    effective = {}
    for d in (-1, 0, 1):
        effective[d] = pick(mats[d], spatial, spatial) - sum(
            (
                pick(mats[i], spatial, aux) * inverse * pick(mats[d - i], aux, spatial)
                for i in (-1, 0, 1)
                if abs(d - i) <= 1
            ),
            Mat(6, 6),
        )
    assert effective[0] == -2 * effective[1] and effective[-1] == effective[1]
    assert effective[1].det() == Q(-1, 4)
    # Principal Einstein symbol in a temporal metric gauge, wave along z.
    from gravity.compact_binary.principal import PAIRS, einstein

    strain = [i for i, (a, b) in enumerate(PAIRS) if a and b]
    for frequency in (-1, 1):
        E = pick(einstein(Mat(4, 1, [frequency, 0, 0, 1])), strain, strain)
        assert E.rank() == 4
        # TT: hxx=-hyy or hxy. The other four strains have invertible restriction.
        T = Mat(
            [
                [1, 0, 0, 0, 0, 0],
                [0, 0, 1, 0, 0, 0],
                [0, 0, 0, 0, 1, 0],
                [0, 0, 0, 0, 0, 1],
            ]
        ).transpose()
        # First vector e_xx is a complement to the traceless polarization.
        assert (T.transpose() * E * T).det()
    return str(effective[1].det())


if __name__ == "__main__":
    import json

    print(
        json.dumps(
            [
                verify(t)
                | {
                    "aux_abs_lower": auxiliary(t),
                    "homogeneous_leading_det": homogeneous(t),
                }
                for t in (1, -1)
            ],
            indent=2,
        )
    )
