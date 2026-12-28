"""Test the timing certificate and price actual acquisition on the same initial state."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from ..lifetime.cell import D, branch
from ..lifetime.mark import RULES
from ..lifetime.planner import passive

CEILING = ((0,0,4,13,14,16),(9,10,13,26,28,32),(18,19,21,31,32,34))


def clock():
    """Give the survivor K, plus a perfect probe, and try every subsequent local rule."""
    def bound(e,m):
        return CEILING[(e-1)//2][m-1]

    flags, checked, claims = [],0,[]
    for e,m,k in product(range(1,7),range(1,7),range(2)):
        def expectation(op):
            return sum(w[k]*(10+bound(x,y)) for x,y,*w in branch(6,e,m,16,*op))
        values = [sum(map(expectation,rule)) for rule in RULES]
        checked += len(values)
        margin = D*bound(e,m)-max(values)
        if margin<0:
            flags.append([e,m,k,margin])
        claims.append(margin)
    prefix = [passive(6,3,8,t,True) for t in range(1,5)]
    if not all(score > min(F(i,2),F(11,5)) for i,score in enumerate(prefix,1)):
        flags.append("prefix")
    return dict(flags=flags,checked=checked,margin=min(claims),prefix=list(map(str,prefix)))


@lru_cache(None)
def pairs(q):
    """Live and signed information masses from all first decisions, pooled by hit flag."""
    bank = set()
    for rule in RULES:
        pools = [[0,0],[0,0]]
        for op in rule:
            for _,_,x,y in branch(6,3,8,q,*op):
                pools[op[2]][0] += x+y
                pools[op[2]][1] += abs(x-y)
        bank.add((rule[0][0]>=0,tuple(map(tuple,pools))))
    return sorted(bank)


def options(q,r,b,s,t):
    # The answer is the locally better guess. A failed transfer prepares a fair bit.
    best = {}
    for test,pools in pairs(q):
        own = [s*(n+r*e)/(4*D) for n,e in pools]
        send = [t*(n+b*r*e)/(4*D) for n,e in pools]
        candidate = dict(own=sum(own),send=sum(send),flag=sum(map(max,own,send)))
        for key,value in candidate.items():
            name = key if test else "skip_"+key
            best[name] = max(best.get(name,0),value)
    return best
