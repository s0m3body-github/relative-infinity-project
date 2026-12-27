"""Finite observation costs under private sampling and an announced-test control."""
from fractions import Fraction as F
from math import ceil, log, log1p
import json
import numpy as np
from ..courier import reference_study as source
from .readout import q

CUTS = json.loads((source.D/"reference.json").read_bytes())["results"]["tolerances"]["data"]


def enclosure(x,n):
    """Integer endpoints in units of 10^-40. All factors are positive."""
    scale = 10**40
    def times(a,b):
        return a[0]*b[0]//scale,-((-a[1]*b[1])//scale)
    a = (scale,scale)
    b = (int(x*scale),ceil(x*scale))
    while n:
        if n&1:
            a = times(a,b)
        b = times(b,b)
        n //= 2
    return tuple(F(y,scale) for y in a)


def budget(mode,denom,prob=F(1)):
    cost = 1 if mode=="any" else 7
    a,b = (F(CUTS[mode][k])*prob/cost for k in ("lower","upper"))
    n = ceil(-log(denom)/log1p(-float(a)))
    tail = enclosure(1-a,n)[1]
    prior = enclosure(1-b,n-1)[0]
    if not tail<F(1,denom)<prior:
        raise ArithmeticError("ambiguous count")
    return dict(trials=n,pairs=7*n,prior=float(prior),tail=float(tail),
                exact=[str(prior),str(tail)])


def device(copy):
    # Reference, returned spin, third-party record. Logical read in X.
    u = q.tensor((q.I+q.X)/2,q.I)+q.tensor((q.I-q.X)/2,q.X)
    rho = np.kron(q.BELL,(q.I+q.Z)/2)
    if copy:
        rho = q.act(rho,np.kron(q.I,u))
    keep = float(np.trace(q.reduced(rho,[0,1])@q.BELL).real)
    guess = float((1+np.trace(q.reduced(rho,[1,2])@q.tensor(q.X,q.Z)).real)/2)
    return keep**7,guess**7


def announced(leak):
    # The protected control always uses the same undisturbed apparatus.
    return [device(False)[0],device(leak)[1]]


def adaptive(n,audit):
    """Exhaust an adaptive tree. Use the last two test choices to switch losses."""
    # These are conditional, attainable per-round all-pair costs. Conditions
    # depend only on previous announced tests. A mixed fault flips one pair.
    live = {(0,0):(F(1),F(1))}
    for _ in range(n):
        later = {}
        for (history,total),(mass,weighted) in live.items():
            k = (0,1,6,3)[history]
            safe = 1-audit*F(k,8)
            for bit,p in enumerate((1-audit,audit*(1-F(k,8)))):
                key = ((2*history+bit)%4,total+k)
                x,y = later.get(key,(0,0))
                later[key] = (x+mass*p,y+weighted*p/safe)
        live = later
    assert sum(y for x,y in live.values())==1
    groups = {}
    for (_,total),(x,_) in live.items():
        groups[total] = groups.get(total,0)+x
    tail = F(0)
    for k in sorted(groups,reverse=True):
        tail += groups[k]
        assert tail<=(1-audit*F(k,8*n))**n
    return dict(checked=len(groups),survive=float(tail))
