"""Forward population on the reachable sorted margins of the least-margin policy."""
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as F
from math import prod

from .meter import live
from .chain import difference


def forward(j,k,deadline):
    @lru_cache(None)
    def step(state):
        d,*rest = state
        a = tuple(sorted([d+1]+rest))
        b = tuple([d-1]+rest)
        return ((a,1),(b,64-j*j)) if d else ((a,2),)

    @lru_cache(None)
    def weights(state):
        return prod(live(j,d) for d in state), prod(difference(j,d) for d in state)

    hist = {(0,)*k:1}
    out = {}
    for n in range(deadline+1):
        den,bias = 0,0
        nxt = defaultdict(int)
        for state,w in hist.items():
            a,b = weights(state)
            den += a*w
            bias += b*w
            for key,rate in step(state):
                if rate:
                    nxt[key] += rate*w
        if den!=2**k*16**n:
            raise ArithmeticError("lost observations")
        out[n] = F(den+bias,2*den)
        if n and out[n]<out[n-1]:
            raise ArithmeticError("lost value")
        hist = nxt
    return out
