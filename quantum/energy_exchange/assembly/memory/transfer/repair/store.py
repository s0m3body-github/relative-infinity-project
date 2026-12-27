"""One reversible finite register on a body. The caller supplies no time index."""
from fractions import Fraction
from itertools import accumulate
from math import comb, prod
from functools import lru_cache
from . import block as b
from .flight import EDGES
from .. import passage as p


@lru_cache(None)
def size(n, k):
    return sum(comb(n, j)*7**j for j in range(k+1))


def pack(data, n):
    # Rank by weight, colexicographic rank of occupied slots, then base-seven digits.
    items = sorted(data.items())
    w = len(items)
    index = sum(comb(i, j+1) for j, (i, _) in enumerate(items))
    tail = sum((x-1)*7**j for j, (_, x) in enumerate(items))
    return size(n, w-1)+index*7**w+tail


def unpack(index, n, k):
    assert 0 <= index < size(n, k)
    w = next(j for j in range(k+1) if index < size(n, j))
    rank, digits = divmod(index-size(n, w-1), 7**w)
    out = {}
    i = n-1
    for j in range(w, 0, -1):
        while comb(i, j) > rank:
            i -= 1
        rank -= comb(i, j)
        out[i] = 1+(digits//7**(j-1)) % 7
        i -= 1
    return out


def step(index, scratch, n, k, inverse=False):
    if index >= size(n, k):
        return index, scratch
    data = unpack(index, n, k)
    if not inverse:
        data = {(i+1) % n: v for i, v in data.items()}
    old = data.get(0, 0)
    if len(data)-int(bool(old))+int(bool(scratch)) <= k:
        data.pop(0, None)
        if scratch:
            data[0] = scratch
        scratch = old
    if inverse:
        data = {(i-1) % n: v for i, v in data.items()}
    return pack(data, n), scratch


def joint(rate):
    # P(empty, correct), P(empty, logical Z), P(nonempty, correct), P(nonempty, Z)
    r = Fraction(str(rate))
    n, d = r.numerator, r.denominator
    cells = [0]*4
    for mask in range(128):
        syndrome = int(b.SYN[mask])
        wrong = int(b.ODD[mask ^ int(b.FIX[syndrome])])
        w = mask.bit_count()
        cells[2*int(bool(syndrome))+wrong] += n**w*(d-n)**(7-w)
    return *cells, d**7


def prefix(length, sensitive, cells):
    a, e, c, f = cells
    poly = [1]
    for i in range(length):
        low, high = (a-e, c-f) if i < sensitive else (a+e, c+f)
        poly = [low*v+high*w for v, w in zip(poly+[0], [0]+poly)]
    return list(accumulate(poly))


def exposures(parity):
    words = ["IXXX"] if parity else [a+"III" for a in "XYZ"]
    counts = [[0]*4 for _ in range(1+len(words))]
    for edge in EDGES*(11 if parity else 12):
        words = [p.push(w, (edge,))[1] for w in words]
        for j in edge:
            counts[0][j] += 1
            for i, word in enumerate(words):
                counts[i+1][j] += int(word[j] in "XY")
    assert [sum(v) for v in counts[1:]] == ([142] if parity else [160, 80, 80])
    return counts


def audit(rate, parity):
    counts, *axes = exposures(parity)
    cells = joint(rate)
    d = cells[-1]
    whole = d**sum(counts)
    tables = [[prefix(n, h, cells[:4]) for n, h in zip(counts, active)]
              for active in [[0]*4]+axes]
    assert all(v[-1] == d**n for v, n in zip(tables[0], counts))
    width = len(tables)

    def evaluate(caps):
        joint = [prod(v[k] for v, k in zip(group, caps)) for group in tables]
        failed = whole-joint[0]
        lo = sum(joint)
        hi = lo+width*failed
        assert 0 <= lo <= hi <= width*whole
        return dict(caps=caps, overflow=failed/whole, lo=lo/(width*whole),
                    hi=hi/(width*whole),
                    tailored=12+sum((size(n, k)-1).bit_length() for n, k in zip(counts, caps)))

    table = []
    for k in range(109):
        caps = [min(n, k) for n in counts]
        item = evaluate(caps)
        item["common"] = 12+4*(size(108, k)-1).bit_length()
        table.append(item)

    def select(limit):
        k = next(k for k in range(109) if limit*(whole-prod(
            v[min(n, k)] for n, v in zip(counts, tables[0]))) <= whole)
        # Separately give each tailored register up to one quarter of the risk.
        caps = [next(j for j, mass in enumerate(v) if 4*limit*(v[-1]-mass) <= v[-1])
                for v in tables[0]]
        return dict(k=k, same=table[k], split=evaluate(caps))

    return dict(counts=counts, axes=axes, h=(cells[2]+cells[3])/d, table=table,
                loose=select(1000), tight=select(1000000))
