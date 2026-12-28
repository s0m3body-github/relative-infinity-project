"""Separate forward belief recursion from physical trajectories for small racks."""
from fractions import Fraction as F
from functools import lru_cache
from .channel import UNIT, physical


@lru_cache(None)
def tree(h,b,p,w,keep):
    if not h:
        return F(1)
    def action(c,y,a):
        left,right = (physical(c,d)[y,a] for d in (0,1))
        value = F(0)
        for u,v in (zip(left,right) if keep else [(sum(left),sum(right))]):
            mass = p*u+(1-p)*v
            if mass:
                belief = w+(1-2*w)*p*u/mass
                value += mass*tree(h-1,b-c,belief,w,keep)/UNIT
        return value
    def trip(c):
        return sum(max(action(c,y,a) for a in ((-1,0,1) if c else (-1,)))
                   for y in range(2 if c else 1))
    return max(trip(c) for c in (0,2,3) if c<=b)
