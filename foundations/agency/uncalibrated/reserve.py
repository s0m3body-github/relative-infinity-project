"""One clock, two single-head visits and a conditional second debit."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache

from ..receipts.bridge import transit
from .channel import R,tv
from .body import table,forward


def shadow(row):
    # The waiting twin retains the even member of the pair.
    out = defaultdict(F)
    for (e,m),p in row.items():
        out[e+e%2,m] += p
    return dict(out)


def dispatch(z,d,guard):
    """First attempt, d-1 idle, then an attempt on first return and eligibility."""
    idle = forward(z,"-"*(d+1),0)[0]
    active = forward(z,"I"+"-"*(d-1),1)[0]
    row,joint = defaultdict(F),defaultdict(F)
    for s,p in active.items():
        attempt = R if (s[0]%2==0 or not guard) and s[0]>1 else F(0)
        for fee,weight in ((1,attempt),(0,1-attempt)):
            if not weight:
                continue
            for u,q in transit(s,fee).items():
                row[u] += p*weight*q
                if fee:
                    joint[u] += p*weight*q*R
    if guard and shadow(row)!=idle:
        raise ArithmeticError("lost shadow")
    return idle,dict(row),dict(joint)


@lru_cache(None)
def rest(z,eta):
    # Alter just the idle exposure AFTER practice. Mean energy drain stays 1/2.
    if not 0<=eta<=F(1,2):
        raise ValueError(eta)
    e,m = z
    out = defaultdict(F)
    for i in (0,1):
        a,b = min(8,e+6*i)-2,min(8,m+6*(1-i))-2
        for x,p in enumerate((F(3,4)-eta/2,eta,F(1,4)-eta/2)):
            for y,q in enumerate((F(1,4),F(3,4))):
                if p and a>x and b>y:
                    out[a-x,b-y] += p*q/2
    return dict(out)


@lru_cache(None)
def tail(z,n,eta):
    if not n:
        x,y = table(z)
        return x,y-x,F(1)
    w = [F(0)]*3
    for s,p in rest(z,eta).items():
        for i,v in enumerate(tail(s,n-1,eta)):
            w[i] += p*v
    return tuple(w)


variation = lru_cache(None)(tv)


def score(rows,d,n,eta):
    idle,active,joint = rows

    def apply(row,i):
        return sum((p*tail(s,n,eta)[i] for s,p in row.items()),F(0))

    wait,donor = apply(idle,0),apply(active,0)
    intact = donor+variation(d)*apply(joint,1)
    ceiling = wait+apply(idle,1)
    if not donor<=wait<=ceiling or not donor<=intact<=ceiling:
        raise ArithmeticError("unearned information")
    return dict(wait=wait,donor=donor,intact=intact,known=ceiling,net=intact-wait,
                alive=apply(active,2),passive=apply(idle,2))


def survey(z,d,guard,eta=F(0),limit=96):
    rows = dispatch(z,d,guard)
    vals = [score(rows,d,n,eta) for n in range(limit+1)]
    if not eta and guard and any(r["alive"]!=r["passive"] for r in vals):
        raise ArithmeticError("cost coupling")
    pos = [i for i,r in enumerate(vals) if r["net"]>0]
    best = max(pos,key=lambda i:vals[i]["net"]) if pos else None
    changes = [i for i in range(1,len(vals)) if (vals[i]["net"]>0)!=(vals[i-1]["net"]>0)]
    return dict(wins=len(pos),first=pos[0] if pos else None,best=best,changes=changes,
                peak=vals[best] if pos else None,
                end=vals[-1]["net"] if z==(8,8) and d==2 else None)
