"""Can one paid pilot beat idle supply rounds even with very generous gifts?"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from ..receipts.bridge import transit
from ..drift.latch import live
from .channel import PAIR, R
from .body import STARTS, table, forward


@lru_cache(None)
def informed(z,g,c):
    # Give the true polarity at tick -1. By reflection it suffices to set it to +.
    # Increase the quality of the slow contacts by an outward rational bound.
    w,b = live(z,"-"),live(z,"O")
    total = mass = F(0)
    for x,y in product((-1,0,1),repeat=2):
        p,v = F(1),c
        for sign in (x,y):
            v *= g
            if sign:
                p,v = R*(p+sign*v)/2,R*(v+sign*p*c*c)/2
            else:
                p,v = p*(1-R),v*(1-R)
        v *= g
        total += max(w*p,b*(p+R*abs(v)))/2
        mass += p
    if mass!=1:
        raise ArithmeticError("mask")
    return total


@lru_cache(None)
def terminal(z):
    row,_ = forward(z,"II",1)
    upper = F(0)
    for (g,u),c in zip(PAIR,(F(1),F(49,60))):
        if c*c<u:
            raise ArithmeticError("contact quality")
        upper += sum(p*informed(cell,g,c) for cell,p in row.items())/2
    a,b = table(z)
    if not a<=b<=upper or (not a and upper):
        raise ArithmeticError("terminal bounds")
    return a,b,upper


@lru_cache(None)
def ratio(i):
    return max(terminal(s)[i]/terminal(s)[0] for s in STARTS if terminal(s)[0])


@lru_cache(None)
def row(z,h,fee):
    # 32^h times the surviving reserve distribution after h ticks.
    if h==1:
        return {s:int(p*32) for s,p in transit(z,fee).items()}
    nxt = defaultdict(int)
    for s,p in row(z,h-1,fee).items():
        for u,q in row(s,1,0).items():
            nxt[u] += p*q
    return dict(nxt)


def prefix(z,h,fee):
    w = row(z,h,fee)
    return tuple(sum((p*terminal(s)[i] for s,p in w.items()),F(0))/32**h for i in range(3))


def receipt(z,h):
    left,right = row(z,h,0),row(z,h,1)
    # A missing right row is a dead pilot, so no finite ratio is required.
    m = min((F(left.get(s,0),p) for s,p in right.items()),default=F(10))
    return m,len(right)


def certificate(z,hmax=24):
    bounds = [ratio(1),ratio(2)]
    result = []
    for k,b in enumerate(bounds,1):
        gap = []
        ratios = []
        for h in range(1,hmax+1):
            d = prefix(z,h,0)[0]-prefix(z,h,1)[k]
            m,n = receipt(z,h)
            gap.append(d)
            ratios.append(m)
            if not n or m>=b:
                break
        result.append(dict(finite=len(gap),proved=(not n or m>=b),tail=m if n else None,
                           earlier=ratios[:-1],slack=gap,exceptions=[i+1 for i,t in enumerate(gap) if t<0],
                           ties=[i+1 for i,t in enumerate(gap) if not t]))
    return result
