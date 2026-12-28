"""Dependence in three unseen tapes compared with their separate marginals."""
from itertools import product, combinations
import math
import numpy as np

# Index 0,1 are constant signs, 2,3 preserve or invert the initial sign.
MAPS = np.array([[1,1], [-1,-1], [1,-1], [-1,1]])
WORDS = tuple(product(range(4), repeat=3))
I = np.array(WORDS)
SUBSETS = list(combinations(range(64), 2))
S = MAPS.sum(axis=1)/2
B = (MAPS[:,0]-MAPS[:,1])/2
FIXED = -.5*np.prod(S[I], axis=1)
RETAINED = np.prod(B[I], axis=1)


def entropy(p):
    return -sum(float(x)*math.log2(x) for x in p if x > 0)


def divergence(m, ref):
    ans = 0.
    for sign in (-1, 1):
        p, q = (1+sign*m)/2, (1+sign*ref)/2
        if p > 0:
            ans += p*math.log2(p/q)
    return ans


def compare(p, v):
    marginal = np.array([np.bincount(j, weights=p, minlength=4) for j in I.T])
    independent = np.prod(marginal[np.arange(3), I], axis=1)
    tc = sum(entropy(x) for x in marginal)-entropy(p)
    conditional = FIXED+v*RETAINED
    m, m0 = float(p @ conditional), float(independent @ conditional)
    norms = (marginal @ S)**2+(marginal @ B)**2
    bound = math.sqrt(float(np.prod(norms)))
    limit = max(.5, v)
    return dict(tc=tc, score=m, private=m0, B=bound, direct=divergence(m,m0),
                scaled=divergence(m/limit,m0/limit),
                refresh=divergence(abs(m), min(abs(m),bound)))


def mask(alpha, keep):
    sign = RETAINED if keep else 2*FIXED
    return (np.abs(sign)+alpha*sign)/8


def redundant(p):
    # Append the same unused fair bit to all three variables. Construct
    # the augmented marginals and the joint law explicitly.
    local = [np.bincount(j, weights=p, minlength=4) for j in I.T]
    return sum(entropy(np.repeat(x/2,2)) for x in local)-entropy(np.repeat(p/2,2))


def trial(v, shard):
    rng = np.random.default_rng(5400+shard)
    flags = set()
    least, worst = 1., 0.
    count = 0
    for i, j in SUBSETS[shard::8]:
        for mass in (.125, .25, .5, .75, .875):
            p = np.zeros(64)
            p[i], p[j] = mass, 1-mass
            x = compare(p,v)
            least = min(least,x["tc"]-x["scaled"],x["tc"]-x["direct"],
                        x["tc"]-x["refresh"],x["B"]-abs(x["private"]))
            count += 1
    for _ in range(128):
        p = rng.integers(1,65,size=64).astype(float)
        x = compare(p/p.sum(),v)
        least = min(least,x["tc"]-x["scaled"],x["tc"]-x["direct"],
                    x["tc"]-x["refresh"],x["B"]-abs(x["private"]))
    for k in range(-64+shard,65,8):
        alpha = k/64
        for keep in (False, True):
            p = mask(alpha,keep)
            x = compare(p,v)
            limit = v if keep else .5
            worst = max(worst, abs(x["score"]-limit*alpha), x["B"],
                        abs(x["tc"]-divergence(alpha,0)), abs(redundant(p)-x["tc"]-2))
            if limit == max(v,.5):
                worst = max(worst, abs(x["tc"]-x["scaled"]))
    # Independent sum over each allowed earlier setting and output.
    for i, maps in enumerate(WORDS):
        score = 0.
        for eta in (1, -1, -1, -1):
            for bits in product(range(2),repeat=3):
                prob = (1+eta*(-1)**sum(bits)*v)/8
                score += prob*eta*math.prod(int(MAPS[a,b]) for a,b in zip(maps,bits))/4
        worst = max(worst,abs(score-FIXED[i]-v*RETAINED[i]))
    if least < -1e-12 or worst > 1e-12:
        flags.add("bound")
    return dict(flags=sorted(flags), least=least, residual=float(worst), pairs=count,
                dense=128, v=v, shard=shard,
                examples=[compare(mask(a,v >= .5),v) for a in (0.,.5,.75,1.)])
