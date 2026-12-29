"""Treat a change of side as a measurement in time. Keep a second, absolute-state recursion."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb

from .channel import prior,branch,reduce,D,margin
from ..actuator.meter import variation,accuracy


@lru_cache(None)
def track(j,t,left,last,w):
    if not t:
        return (sum(w)+abs(margin(w)))//2
    answers = []
    for side in "IO":
        cost = int(side==last)
        if cost>left:
            continue
        result = 0
        for _,raw in branch(w,side,8,j,8,8):
            f,next_w = reduce(raw)
            result += f*track(j,t-1,left-cost,side,next_w)
        answers.append(result)
    return max(answers)


def cap_raw(j,n,limit):
    return F(track(j,n+1,limit,"-",prior()),8*D**(n+1))


@lru_cache(None)
def votes(j,n,m,x,y):
    # Independent signs H, HA. Each positive or negative increment has weight
    # (8 +/- j). Keep the sign of each accumulated vote here.
    u,v = 8+j,8-j
    def cell(d):
        return u**max(d,0)*v**max(-d,0)
    if n==0:
        return max(cell(x)*cell(y)+cell(-x)*cell(-y),
                   cell(-x)*cell(y)+cell(x)*cell(-y))
    def advance(i,k,left):
        score = 0
        for f in (-1,1):
            # Two opposing votes contribute the common likelihood factor uv.
            w = u*v if f*(i*x+k*y)<0 else 1
            if w:
                score += w*votes(j,n-1,left,x+f*i,y+f*k)
        return score
    switch = advance(0,1,m)
    return max(switch,advance(1,0,m-1)) if m else switch


def cap_votes(j,n,limit):
    return F(votes(j,n,limit,0,0),4*16**n)


def prediction(j,n):
    # The frozen model assumes positive persistence. Ties use a fair guess.
    scores = []
    for k in (j,-j):
        score = sum(comb(n,i)*(8+k)**i*(8-k)**(n-i)*(int(2*i>=n)+int(2*i>n))
                    for i in range(n+1))
        scores.append(F(score,2*16**n))
    if scores[0]!=(1+variation(j,n))/2 or sum(scores)!=1:
        raise ArithmeticError("wrong law")
    return tuple(scores)


def comparison(j,m):
    out = {}
    limit = (1+variation(j,m))/2
    for n in range(1,13):
        best = cap_raw(j,n,m)
        fixed = max(accuracy(j,i,n-i) for i in range(1+min(m,n)))
        spend = min(m,n)
        witness = accuracy(j,spend,n-spend)
        if not limit>=best==cap_votes(j,n,m)>=fixed>=witness:
            raise ArithmeticError(("repeat limit",j,n,m))
        out[n] = dict(best=best,fixed=fixed,spend=witness,ceiling=limit)
    return out
