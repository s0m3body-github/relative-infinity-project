"""Exact observation probabilities without rounding the square root of the contact quality."""
from fractions import Fraction as F
from itertools import product,combinations

from ..drift.latch import live
from ..receipts.bridge import STATION as R


def law(g,u):
    # u is the square of the probability of copying instead of fair replacement.
    if not (0<=g<=1 and 0<=u<=1):
        raise ValueError("outside probability range")
    return F(g),F(u)


PAIR = (law(F(2,5),1),law(F(3,5),F(2,3)))
OLD = (law(F(27,64),1),law(F(3,4),F(9,16)))
SIGNS = (-1,1)


def contrast(v,d=1):
    g,u = v
    return g**d*u


def likelihood(v,times,marks):
    # P = mass, Q = mass times E[c*C | observations] at the latest read.
    g,u = v
    p,z,prev = F(1),F(0),0
    for tick,x in zip(times,marks,strict=True):
        if tick<prev or x not in SIGNS:
            raise ValueError("observation")
        z *= g**(tick-prev)
        p,z = (p+x*z)/2,(z+x*u*p)/2
        prev = tick
    return p,z


def printed(v,times,marks):
    # Average products on a preassigned tape. Unpaired independent signs vanish.
    g,u = v
    s = F(1)
    for n in range(2,len(times)+1,2):
        for indices in combinations(range(len(times)),n):
            term = u**(n//2)
            for i,j in zip(indices[::2],indices[1::2]):
                term *= marks[i]*marks[j]*g**(times[j]-times[i])
            s += term
    return s/2**len(times)


def tv(d,pair=PAIR):
    return sum(abs(likelihood(pair[1],(0,d),x)[0]-likelihood(pair[0],(0,d),x)[0])
               for x in product(SIGNS,repeat=2))/2


def decision(v,cell=(2,6),s=1):
    k,l = contrast(v),contrast(v,2)
    if 1+s*k==0:
        return None
    bias = (k+s*l)/(1+s*k)
    # Condition on two live input returns (s,1). Guess A from the output
    # times the second sign. The controller never receives A.
    p = likelihood(v,(0,1),(s,1))[0]
    hit = likelihood(v,(0,1,2),(s,1,1))[0]/p
    if hit!=(1+bias)/2:
        raise ArithmeticError("prediction")
    wait = live(cell,"-")/2
    buy = live(cell,"O")*(R*hit+(1-R)/2)
    return dict(wait=wait,buy=buy,delta=buy-wait,bias=bias)
