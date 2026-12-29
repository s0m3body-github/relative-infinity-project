"""An auditor tests every kink of a possible terminal decision value for the last sign."""
from functools import lru_cache
from fractions import Fraction as F
from math import prod
from .chain import difference
from .meter import live


def moves(j,r,x,s,i):
    # State is sorted absolute margins and the sign of the endpoint posterior mean.
    d = x[i]
    rest = x[:i]+x[i+1:]
    yield 16*(8-r),x,s
    if d:
        yield r,tuple(sorted(rest+(d+1,))),s
        yield r*(64-j*j),tuple(sorted(rest+(d-1,))),s if d>1 else 0
    else:
        z = tuple(sorted(rest+(1,)))
        yield r,z,1 if z[0] else 0
        yield r,z,-1 if z[0] else 0


def check(j,r,k,n):
    # Uniform reference prior, even if a later decision reprices the two hypotheses.
    states = {((0,)*k,0):0}
    steps = {}
    weights = {}
    kinks = {F(-1),F(0),F(1)}
    for t in range(n+1):
        for x,s in [u for u,b in states.items() if b==t]:
            a = s*prod(difference(j,d) for d in x)
            b = prod(live(j,d) for d in x)
            weights[x,s] = a,b
            kinks.add(F(a,b))
            if t==n:
                continue
            arms = []
            for i,d in enumerate(x):
                if i and d==x[i-1]:
                    continue
                arm = [(m,y,w) for m,y,w in moves(j,r,x,s,i) if m]
                for _,y,w in arm:
                    states.setdefault((y,w),t+1)
                arms.append(arm)
            steps[x,s] = arms

    bad,checked = [],0
    answer = None
    for z in sorted(kinks):
        @lru_cache(None)
        def value(t,x,s):
            nonlocal checked
            if not t:
                a,b = weights[x,s]
                return max(0,z.denominator*a-z.numerator*b)
            choices = [sum(m*value(t-1,y,w) for m,y,w in arm) for arm in steps[x,s]]
            checked += len(choices)
            if choices!=sorted(choices,reverse=True):
                bad.append((z,t,x,s))
            return max(choices)

        for t in range(n+1):
            v = value(t,(0,)*k,0)
            if t==2 and not z:
                answer = F(1,2)+F(v,2**k*128**2)
        value.cache_clear()

    if answer!=F(1,2)+(F(j*r,64)**2/2 if k==2 else 0):
        raise ArithmeticError("symmetric two-slot value")
    return dict(violations=len(bad),first=bad[:1],kinks=len(kinks),
                states=len(states),evaluations=checked,answer=answer)
