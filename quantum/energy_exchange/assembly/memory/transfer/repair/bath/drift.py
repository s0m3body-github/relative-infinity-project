"""Exact detector response on a square of constant velocities, including interior walls."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import ceil, floor
import numpy as np
from ... import handoff as h, passage as p
from .detector import SPEEDS
from .motion import T

EDGES, TIMES = h.route(laps=12)


def itinerary():
    start = [0]*4
    for j, t in enumerate((*TIMES, F(12))):
        for i in EDGES[j] if j < len(EDGES) else range(4):
            yield i, start[i], int(T*t)
            start[i] = int(T*t)


PATH = list(itinerary())
ORIGINS = [int(x*T) for x in h.POSITIONS]
LINES = sorted({(t, (ORIGINS[i]+h.SPEEDS[i]*t) % T)
                for i, a, b in PATH for t in (a, b)})


def partition(v, r):
    # Every change of cyclic wall order is an equality modulo one. Include
    # the fixed launch origin and the three mesh points on each axis.
    cuts = {v-r, v, v+r}
    if r:
        for (u, a), (t, b) in combinations(LINES, 2):
            if t > u:
                lo = ceil(((v-r)*(t-u)-(b-a))/T)
                hi = floor(((v+r)*(t-u)-(b-a))/T)
                cuts.update(F(b-a+T*j, t-u) for j in range(lo, hi+1))
    return sorted(cuts)


def positions(v):
    # Exactly one parity slot per body between its consecutive ordinary
    # encounters. All intervening Zs commute in that slot.
    n, d = v.numerator, v.denominator
    length = d*T
    walls = defaultdict(int)
    mask = 0
    for k, (i, a, b) in enumerate(PATH):
        slope = h.SPEEDS[i]*d-n
        x, y = ORIGINS[i]*d+a*slope, ORIGINS[i]*d+b*slope
        walls[x % length] ^= 1 << k
        walls[y % length] ^= 1 << k
        mask |= ((((y-1)//length-(x-1)//length) % 2) << k)
    result = Counter()
    x = 0
    for y in sorted(walls):
        if y:
            result[mask] += y-x
            mask ^= walls[y]
            x = y
    result[mask] += length-x
    return result


@lru_cache(None)
def track(mask):
    word = "IIII"
    phase = anti = 0
    for k, (i, _, _) in enumerate(PATH):
        anti |= int(word[i] in "XY") << k
        if mask >> k & 1:
            phase += {"I": 0, "X": 1, "Y": -1, "Z": 0}[word[i]]
            word = word[:i]+dict(I="Z", X="Y", Y="X", Z="I")[word[i]]+word[i+1:]
        if k % 2 and k//2 < len(EDGES):
            sign, word = p.push(word, [EDGES[k//2]])
            phase += 2*int(sign == -1)
    return word, phase % 4, anti


def weights(grid):
    rows = [positions(v) for v in grid]
    labels = sorted(set().union(*rows))
    W = np.array([[r[k] for k in labels] for r in rows], dtype=np.int64)
    assert all(int(x) == T*v.denominator for x, v in zip(W.sum(axis=1), grid))
    return labels, W


def products(left, right):
    # Branches I, B, A, (-1)^z AB. Only coincident physical Pauli words
    # interfere after tracing out the mixed mediator.
    cos = [1, 0, -1, 0]
    out = np.empty((len(left), len(right), 3), dtype=np.int64)
    for i, a in enumerate(left):
        P, r, anti = track(a)
        for j, b in enumerate(right):
            Q, s, _ = track(b)
            g = (-1)**(anti & b).bit_count()
            xz = (P == "IIII")*cos[r]*(1-g)
            zx = (Q == "IIII")*cos[s]*(1-g)
            yy = (P == Q)*(cos[(r-s) % 4]-g*cos[(r+s) % 4])
            def hits(u, v, blank):
                return 1+int(u == blank)+int(v == blank)+int(u == v)
            out[i, j] = xz+zx+yy, hits(P, Q, "IIII"), hits(P[0], Q[0], "I")
    return out


def box(key, r):
    v, w = SPEEDS[key]
    gx, gy = partition(v, r), partition(w, r)
    left, A = weights(gx)
    right, B = weights(gy)
    # Bound every product and partial sum in the integer contractions.
    assert 6*int(A.sum(axis=1).max())*int(B.sum(axis=1).max()) < 2**63
    out = products(left, right)
    grids = [A @ np.ascontiguousarray(out[:, :, k]) @ B.T for k in range(3)]
    def at(i, j):
        den = T*T*gx[i].denominator*gy[j].denominator
        return tuple(F(int(m[i, j]), den*c) for c, m in zip((2, 4, 4), grids))
    low = [None]*3
    high = [None]*3
    mesh = []
    for i, x in enumerate(gx):
        for j, y in enumerate(gy):
            z = at(i, j)
            if x in (v-r, v, v+r) and y in (w-r, w, w+r):
                mesh.append([str(x), str(y), *map(str, z)])
            for k, u in enumerate(z):
                point = u, x, y
                if low[k] is None or point < low[k]:
                    low[k] = point
                if high[k] is None or point > high[k]:
                    high[k] = point
    centre = at(gx.index(v), gy.index(w))
    # For each carrier the wall at time t displaces by at most t*r.
    union = centre[0]-6*min(F(1), 2*r*sum(F(t, T) for t, _ in LINES))
    assert low[0][0] >= union
    return dict(radius=str(r), key=key, vertices=[len(gx), len(gy)],
                words=[len(left), len(right)], mesh=mesh, centre=list(map(str, centre)),
                walls=len(LINES), time=str(sum(F(t, T) for t, _ in LINES)),
                witness=list(map(str, low[0])), high=list(map(str, high[0])),
                body=list(map(str, low[1])), local=list(map(str, low[2])),
                low=float(low[0][0]), minimum_return=float(low[1][0]),
                union=float(union), flags=[])
