"""Thresholds at a fair start and a three-state policy at constant polarity."""
from collections import Counter
from fractions import Fraction as F

from .channel import counts, UNIT, WAIT
from .plans import Planner


def static(h,keep):
    # Local memory cells 0=no earlier attempt, 1=one live miss, 2=confirmed.
    pop = Counter({(0,0):1,(0,1):1})
    for left in range(h,0,-1):
        next_pop = Counter()
        for (m,d),mass in pop.items():
            if (m==0 and left<12) or (m==1 and left==1):
                next_pop[m,d] += mass*sum(counts(0,d)[0,WAIT])
            else:
                next_pop[m,d] += mass*sum(counts(3,d)[0,WAIT])
                for j,n in enumerate(counts(3,d)[1,0]):
                    record = 1 if keep and not m and not j else 2
                    next_pop[record,d] += mass*n
        pop = next_pop
    return F(sum(pop.values()),2*UNIT**h)


def interior(h,w):
    return tuple(Planner(w,keep).value(h,3*h) for keep in (True,False))


def boundary(h,keep,bits=56):
    b = F(7,8)**h
    def wins(w):
        return Planner(w,keep).value(h,3*h)>b
    if not wins(F(0)):
        return None
    lo,hi = F(0),F(1,2)
    if wins(hi):
        raise ValueError("unbracketed")
    while hi-lo>F(1,1<<bits):
        mid = (lo+hi)/2
        if wins(mid):
            lo = mid
        else:
            hi = mid
    return lo,hi


def simple(lo,hi):
    """Shortest dyadic denominator giving a strict interior witness."""
    if lo>=hi:
        raise ValueError("empty")
    d = 1
    while True:
        p = F(int(d*lo)+1,d)
        if p<hi:
            return p
        d *= 2
