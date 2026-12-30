"""Sparse conditional placement with the full binomial count distribution."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import comb

from ..finite.blind import base, observed
from ..finite.noise import RATE

N = 32
E = F(1, 100)
M = 25
SEEDS = ("natural", "cycle")
PARTS = [f"{name}-{k}" for name in SEEDS for k in range(N+1)]


def turn(x):
    return ((2*x) % 32) ^ (5 if x >= 16 else 0)


@lru_cache(None)
def maps():
    perm = tuple(range(N))
    out = []
    for _ in range(N-1):
        for shift in range(N):
            out.append(tuple(x ^ shift for x in perm))
        perm = tuple(map(turn, perm))
    if perm != tuple(range(N)):
        raise ArithmeticError("period")
    return tuple(out)


@lru_cache(None)
def seed(name):
    if name == "natural":
        return tuple(range(N))
    if name != "cycle":
        raise ValueError(name)
    return (0,)+tuple(maps()[N*i][1] for i in range(N-1))


def mask(seq):
    return sum(1 << x for x in seq)


@lru_cache(None)
def layer(name, k):
    block = mask(seed(name)[:k])
    if not k:
        return frozenset([0])
    words = frozenset(mask(p[x] for x in seed(name)[:k]) for p in maps())
    if block not in words or len(maps()) % len(words):
        raise ArithmeticError("orbit")
    return words


def positions(x):
    while x:
        bit = x & -x
        yield bit.bit_length()-1
        x -= bit


def supersets(name, k):
    # Every ordinary input at this weight is an image of the same block.
    start = mask(seed(name)[:k])
    return [sum((word & start) == start for word in layer(name, j)) for j in range(k, N+1)]


def stay(k, row, r):
    # Each fault stays a discrepancy. Every clean slot independently joins.
    return sum(num*r**d*(1-r)**(N-k-d) for d, num in enumerate(row))


def paths(name, k, r):
    # Directly enumerate every delivery pattern on a short remaining tail.
    word = mask(seed(name)[:k])
    score = F(0)
    for gates in range(1 << (N-k)):
        result = word | mask(seed(name)[k+i] for i in positions(gates))
        if result in layer(name, result.bit_count()):
            score += r**gates.bit_count()*(1-r)**(N-k-gates.bit_count())
    return score


@lru_cache(None)
def index(name, j):
    columns = [0]*N
    for i, word in enumerate(sorted(layer(name, j))):
        for x in positions(word):
            columns[x] |= 1 << i
    return (1 << len(layer(name, j)))-1, columns


def inspect(name, k, row):
    all_words, bits = index(name, k)
    count = all_words.bit_count()
    if any(v.bit_count()*N != count*k for v in bits):
        raise ArithmeticError("single")
    if any((v & w).bit_count()*N*(N-1) != count*k*(k-1) for v, w in combinations(bits, 2)):
        raise ArithmeticError("pair")
    # Verify every input by column intersections independently of the group reduction.
    for j in range(k, N+1):
        top, columns = index(name, j)
        for word in layer(name, k):
            matches = top
            for i in positions(word):
                matches &= columns[i]
            if matches.bit_count() != row[j-k]:
                raise ArithmeticError("nonuniform inclusion")


def trial(part):
    name, n = part.split("-")
    k = int(n)
    row = supersets(name, k)
    inspect(name, k, row)
    return dict(words=len(layer(name, k)), contain=row)


def weight(k, p):
    return comb(N, k)*p**k*(1-p)**(N-k)


def score(rows, name, r, shuffled=False):
    if shuffled:
        s = E+r*(1-E)
        keep = sum(weight(k, s)*F(rows[f"{name}-{k}"]["words"], comb(N, k)) for k in range(N+1))
    else:
        keep = sum(weight(k, E)*stay(k, rows[f"{name}-{k}"]["contain"], r) for k in range(N+1))
    return observed(1-keep, M)


def review(rows):
    results = {}
    for name in SEEDS:
        if score(rows, name, 0) != base(M) or score(rows, name, 1) != base(M):
            raise ArithmeticError("wire extremes")
        if any(rows[f"{name}-{k}"]["words"] != comb(N, k) for k in (0, 1, 2, 30, 31, 32)):
            raise ArithmeticError("edge layers")
        q = score(rows, name, RATE)
        results[name] = dict(words=sum(rows[f"{name}-{k}"]["words"] for k in range(N+1)),
                             active=float(q), exact=str(q), reaches=q >= F(99, 100),
                             ordinary=float(base(M)), reshuffled=float(score(rows, name, 0, True)),
                             reshuffled_active=float(score(rows, name, RATE, True)),
                             delivery={str(r): float(score(rows, name, r))
                                       for r in (F(1, 8), F(1, 2), F(3, 4), F(7, 8), F(1))})
    # Counting discrepancies alone has the original binomial law on either wire.
    results["three_or_more"] = {key: float(observed(1-sum(weight(k, p) for k in range(3)), M))
                                for key, p in (("ordinary", E), ("active", E+RATE*(1-E)))}
    return results
