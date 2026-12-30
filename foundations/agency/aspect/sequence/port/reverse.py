"""Time reversal of exactly the same accepted writes. Integer enclosures."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb
import json

from . import wire as w
from . import calendar as c

A = c.A
B = 1-A
SLOPES = {8: (7, 17), 12: (4, 11)}
LENGTHS = (1, 3, 5, 9, 15, 25)
PARTS = [f"{size}-{n}-{phase}" for size in SLOPES for n in LENGTHS for phase in range(4)]
UNIT = 10**12


def reverse_order(n, size):
    word = {8: "012"*4+"01010", 12: "012"*8+"013"*2+"033"}[size]
    d = 2*n
    blocks = "".join(str(j)*(d << j) for j in (3, 2, 1, 0))
    return tuple(map(int, word*d+blocks))


def timing(bits, size):
    a, b = SLOPES[size]
    seen = 0
    for t, bit in enumerate(bits, 1):
        seen += bit
        if b*seen > a*t+b:
            raise ArithmeticError("reverse prefix density")

    def gaps(v):
        pos = [i for i, x in enumerate(v) if x]
        return sorted(j-i for i, j in zip(pos, pos[1:]))

    if gaps(bits) != gaps(bits[::-1]) or 4*seen != len(bits):
        raise ArithmeticError("unequal gap distribution or count")
    x = int("".join(map(str, bits)), 2)
    y = int("".join(map(str, bits[::-1])), 2)
    for lag in range(len(bits)):
        if (x & (x >> lag)).bit_count() != (y & (y >> lag)).bit_count():
            raise ArithmeticError("autocorrelation")
    return len(bits)


def best(n, pattern):
    """Short exhaustive optimum, including an oracle for the eventual ordinary rate."""
    @lru_cache(None)
    def value(j, s, lo, hi, alt):
        if j == len(pattern):
            p = w.z(A, s)
            return max(lo, alt*(1-p))+max(hi, alt*p)
        v = F(0)
        q = w.prob(A, s)
        for y, l, h, u in ((1, A, B, q), (-1, B, A, 1-q)):
            moves = (-1, 1) if pattern[j] else (y,)
            v += max(value(j+1, s+x, lo*l, hi*h, alt*u) for x in moves)
        return v

    result = F(0)
    for i in range(n+1):
        lo, hi = A**i*B**(n-i)/2, B**i*A**(n-i)/2
        result += comb(n, i)*value(0, 2*i-n, lo, hi, lo+hi)
    return result/2


def overlap(n, pattern, bits):
    # Couple the first n emissions exactly. Condition on the latent high sign.
    scale = 1 << bits
    law = {2*i-n: int(scale*comb(n, i)*A**(n-i)*B**i) for i in range(n+1)}
    for accepts in pattern:
        nxt = Counter()
        for s, weight in law.items():
            q = w.prob(A, s)
            yes = weight*q.numerator//q.denominator
            no = weight//8
            if yes:
                nxt[s+1-2*accepts] += yes
            if no:
                nxt[s-1] += no
        law = nxt
    # Lower bound for every suffix length by matching its high mixture component.
    return F(sum((v*w.z(A, s))//1 for s, v in law.items()), scale)


def projected(seq, n, bits):
    lo, err = c.bound(n, seq, bits)
    back, err_back = c.bound(n, seq[::-1], bits)
    common = overlap(n, seq, bits)
    if lo-err > 1-common/2 or back+err_back < c.guarantee(n):
        raise ArithmeticError("inconsistent decision bounds")
    return lo, err, back, err_back, common


def trial(part):
    size, n, phase = map(int, part.split("-"))
    schedule = reverse_order(n, size)
    seq = tuple(int(j == phase) for j in schedule)
    lags = timing(seq, size)
    x, e, y, f, u = projected(seq, n, 128)
    small, es, other, fs, v = projected(seq, n, 80)
    if abs(x-small) > e+es or abs(y-other) > f+fs or u < v or u-v > F(1, 10**14):
        raise ArithmeticError("resolution")
    return dict(lags=lags, accepted=sum(seq), probes=2*n+len(seq),
                reverse=c.record(x, e), forward=c.record(y, f),
                ceiling=UNIT-(u*UNIT//2))


def review(rows):
    results = {}
    for size, n in product(SLOPES, LENGTHS):
        cells = [rows[f"{size}-{n}-{j}"] for j in range(4)]
        if len({row["accepted"] for row in cells}) != 1:
            raise ArithmeticError("different capacities")
        results[f"{size}-{n}"] = dict(probes=cells[0]["probes"], accepted=cells[0]["accepted"],
                                      forward=sum(d["forward"]["accuracy"] for d in cells)/4,
                                      reverse=sum(d["reverse"]["accuracy"] for d in cells)/4,
                                      upper_1e12=(sum(d["ceiling"] for d in cells)+3)//4,
                                      worst_phase=max(d["ceiling"] for d in cells))
    return results


if __name__ == "__main__":
    data = {part: trial(part) for part in PARTS}
    print(json.dumps(dict(results=data, audit=review(data)), indent=2))
