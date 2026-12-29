"""Check the choice of a least certain edge against every action at every reachable state."""
from fractions import Fraction as F
from functools import lru_cache
from math import prod
from .meter import split, live


def difference(j,d):
    return (8+j)**d-(8-j)**d


def solve(k,j,r,horizon):
    visits = []
    failures = []

    @lru_cache(None)
    def visit(n,state):
        if not n:
            return (prod(live(j,d) for d in state)+prod(difference(j,d) for d in state))//2
        scores = []
        for i,d in enumerate(state):
            if i and d==state[i-1]:
                continue
            rest = state[:i]+state[i+1:]
            value = sum(m*visit(n-1,tuple(sorted(rest+(h,)))) for m,h in split(d,j,r))
            scores.append(value)
        visits.append(len(scores))
        if scores!=sorted(scores,reverse=True):
            failures.append((n,state,scores))
        return max(scores)

    values = {n:F(visit(n,(0,)*k),2**k*128**n) for n in range(horizon+1)}
    return dict(values=values,states=len(visits),actions=sum(visits),violations=len(failures),
                first=failures[:1])


def unequal(j,k,r,horizon):
    @lru_cache(None)
    def visit(n,x,y):
        if not n:
            val = (live(j,x)*live(k,y)+difference(j,x)*difference(k,y))//2
            return val,val
        lhs = difference(j,x)*live(k,y)
        rhs = difference(k,y)*live(j,x)
        choices = []
        for a,b,i in ((x,y,j),(y,x,k)):
            col = [0,0]
            for w,h in split(a,i,r):
                vals = visit(n-1,h,b) if not choices else visit(n-1,b,h)
                for pos in (0,1):
                    col[pos] += w*vals[pos]
            choices.append(col)
        return (max(z[0] for z in choices),
                max(z[1] for z,ok in zip(choices,(lhs<=rhs,lhs>=rhs)) if ok))

    gaps = {}
    for n in range(1,horizon+1):
        a,b = visit(n,0,0)
        if a<b:
            raise ArithmeticError("access")
        gaps[n] = F(a-b,4*128**n)
    return dict(gap=max(gaps.values()),first=next((k for k,v in gaps.items() if v),None),
                gaps=gaps)
