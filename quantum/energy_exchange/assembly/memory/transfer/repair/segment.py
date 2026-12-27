"""One interval between successive local corrections, retaining joint syndromes."""
from collections import Counter
from functools import lru_cache
import numpy as np
from .. import passage as p
from . import block as b
from .flight import EDGES


@lru_cache(None)
def propagated(length):
    edges = EDGES*length
    return [p.push("I"*i+"Z"+"I"*(3-i), edges[j+1:])[1]
            for j, edge in enumerate(edges) for i in edge]


def project(start, end, axis):
    # This observable is known to the analyst. No local mechanism consumes it.
    word = p.push(axis+"III", EDGES*end)[1]
    sel = [(j, 1-k) for j, a in enumerate(word) for k, active in enumerate(p.XZ[a]) if active]
    masks = [sum(p.XZ[w[j]][k] << s for s, (j, k) in enumerate(sel))
             for w in propagated(end-start)]
    return len(sel), masks


def spectrum(masks, m):
    distribution = Counter(masks)
    return [sum(n for v, n in distribution.items() if (u & v).bit_count() % 2)
            for u in range(1 << m)]


@lru_cache(None)
def groups(m):
    # Classify linear maps from F2^3 by image. Their nonzero inputs index rails.
    all_bits = (1 << m)-1
    data = []
    for rank, maps in enumerate((1, 7, 42, 168)):
        for rows in b.spaces(m, rank):
            space, used = [0], 0
            for row in rows:
                space += [i ^ row for i in space]
                used |= row
            data.append((maps*(-3)**(m-used.bit_count()), 8 >> rank,
                         tuple(all_bits ^ i for i in space)))
    return data


def polynomial(masks, m):
    power = spectrum(masks, m)
    out = Counter()
    for weight, repeats, columns in groups(m):
        k = repeats*sum(power[i] for i in columns)-power[-1]
        out[k] += weight
    return 4**m, {k: v for k, v in sorted(out.items()) if v}


def direct(masks, m):
    # Second summation, one choice of dual row per observed component.
    # Boolean dot products in each column are calculated on the fly.
    assert m <= 6
    choices = np.arange(8**m)
    weights = np.ones_like(choices)
    counts = np.zeros_like(choices)
    for k in range(m):
        weights *= np.where(((choices >> (3*k)) & 7) == 0, -3, 1)
    for rail in range(1, 8):
        mask = np.zeros_like(choices)
        for k in range(m):
            mask |= (1-b.ODD[(choices >> (3*k)) & rail]) << k
        for bit, count in Counter(masks).items():
            counts += count*b.ODD[mask & bit]
    histogram = np.zeros(7*len(masks)+1, dtype=np.int64)
    np.add.at(histogram, counts, weights)
    return 4**m, {i: int(v) for i, v in enumerate(histogram) if v}


def record(start, end, axis):
    m, masks = project(start, end, axis)
    den, poly = polynomial(masks, m)
    assert (den, poly) == direct(masks, m)
    assert sum(poly.values()) == den and min(poly) > 0
    assert sum(k*v for k, v in poly.items()) == 0
    # Distinct erroneous columns. A component sees a logical error precisely
    # when both propagated masks contain it. Same-column pairs always cancel
    # or look like one correctable error on that column.
    two = 21*sum(1 for u in masks for v in masks if (u & v).bit_count() % 2)
    assert sum(k*(k-1)*v for k, v in poly.items()) == -den*two
    power = spectrum(masks, m)
    return dict(m=m, den=den, coeff={str(k): v for k, v in poly.items()},
                marginals=[power[1 << j] for j in range(m)], common=power[-1], two=two)
