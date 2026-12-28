"""Exhaustive search over debit subsets, including an unlabelled mixture of laws."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import lcm

from .mark import D, RULES, FIRST, FINAL, SKIP, vector, history, dot

MIX = ((F(0),F(0)),(F(1,98),F(7,72)))


def cheaper(rho):
    survival = expense = F(0)
    for e,m,hit,w in history(FIRST):
        write = hit and e==6 and m<=2
        if write:
            expense += F(sum(w),2*D)
        for refill,prob in ((True,rho),(False,1-rho)):
            read = e-int(write and not refill)
            direct = (read==5 and m<=2) or (read==4 and m>=4)
            survival += prob*F(dot(w,vector(read,m,FINAL if direct else SKIP)),2*D*D)
    return survival,expense


@lru_cache(None)
def all_returns(e,m):
    return set(vector(e,m,rule) for rule in RULES)


def enumerate_codes(scenarios):
    # Weights of (no refill, then refill) crossed with (keep, reverse) polarity.
    weights = [sum((change*restored for s,rho in scenarios
                    for change in [(1-s,s)[flip]] for restored in [(1-rho,rho)[refill]]),F(0))
               for refill,flip in product((0,1),repeat=2)]
    den = lcm(*(w.denominator for w in weights))
    a,b,c,d = [int(x*den) for x in weights]

    @lru_cache(None)
    def score(e,m,x,y):
        return max(x*i+y*j for i,j in all_returns(e,m))

    def local(e,m,branches):
        # Exhaust all subsets of the reports ending at one physical location.
        # E=5 and low M cannot occur before the extra debit.
        groups = [False,True] if e==6 and m<=2 else [False]
        for bits in product(groups,repeat=len(branches)):
            pools = Counter()
            charge = 0
            for write,(x,y) in zip(bits,branches):
                charge += write*(x+y)
                pools[e-write,0] += a*x+b*y
                pools[e-write,1] += a*y+b*x
                pools[e,0] += c*x+d*y
                pools[e,1] += c*y+d*x
            value = sum(score(u,m,pools[u,0],pools[u,1]) for u in {k[0] for k in pools})
            yield value,-charge

    best = (0,0)
    for rule in RULES:
        pools = defaultdict(list)
        for e,m,_,weights in history(rule):
            pools[e,m].append(weights)
        result = [max(local(e,m,v)) for (e,m),v in pools.items()]
        best = max(best,tuple(map(sum,zip(*result))))
    return F(best[0],2*D*D*den*len(scenarios)),F(-best[1],2*D)
