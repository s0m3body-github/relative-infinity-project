"""Check a finite inequality that covers arbitrarily long sequences of idle supplies."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache

from .body import table
from .channel import R,tv
from .reserve import dispatch,shadow,score,rest
from .trace import Operator

STATES = [(e,m) for e in (2,4,6) for m in range(1,7)]


def matrices():
    full,gap = {},{}
    for e,m in STATES:
        z = e,m
        full[z] = rest(z,F(0))
        low = rest((e-1,m),F(0))
        gap[z] = shadow({s:p for s,p in low.items() if s[0]%2})
        if shadow(low)!=full[z] or any(p>full[z][s] for s,p in gap[z].items()):
            raise ArithmeticError("coalescence")
    return full,gap


def mul(row,kernel):
    new = defaultdict(F)
    for z,p in row.items():
        for s,q in kernel[z].items():
            new[s] += p*q
    return dict(new)


def back(kernel,v):
    return {z:sum((p*v[s] for s,p in row.items()),F(0)) for z,row in kernel.items()}


@lru_cache(None)
def vectors():
    full,gap = matrices()
    bonus,price = {},{}
    for e,m in STATES:
        x,y = table((e,m))
        bonus[e,m] = y-x
        price[e,m] = y-table((e-1,m))[0]
        if not price[e,m]>=bonus[e,m]>=0:
            raise ArithmeticError("monotonicity")
    yield_rows = []
    for _ in range(97):
        yield_rows.append((bonus,price))
        bonus,price = back(full,bonus),back(gap,price)
    return yield_rows


def certify(z,d):
    full,gap = matrices()
    idle,active,joint = dispatch(z,d,True)
    loss = shadow({s:p for s,p in active.items() if s[0]%2})
    gain = {s:tv(d)*p for s,p in shadow(joint).items()}
    cycle = [(4,6),(6,4)]
    if not all(full[s].get(cycle[1-i],0)>0 for i,s in enumerate(cycle)):
        raise ArithmeticError("cycle")
    if not any(gain.values()):
        return dict(verified=False)
    for k in range(25):
        if (any(gain.get(s,0) for s in cycle) and
                all(gain.get(s,0)>0 for s in loss)):
            # An upper bound on the deficit compared with the available benefit.
            t = max((p/gain[s] for s,p in loss.items()),default=F(0))
            for j,(u,v) in enumerate(vectors()[:97-k]):
                if (all(t*v[s]<=u[s] for s in STATES) and
                        all(t*v[s]<u[s] for s in cycle)):
                    return dict(verified=True,k=k,j=j,t=t,fromWait=k+j)
        gain,loss = mul(gain,full),mul(loss,gap)
    return dict(verified=False)


def direct(eta,limit):
    # Independent forward path. Include the first return, eligibility and
    # second return; retain holes until the terminal signed-history calculation.
    out = {(8,8,0):F(1)}
    op = Operator("relative")

    @lru_cache(None)
    def rate(z,both):
        if not both:
            return op.end(z,())[0]
        # All pilot signs, using the same continuous reference. Store products only.
        return sum(op.end(z,(i,0,j))[0] for i in (-1,1) for j in (-1,1))

    for tick in range(limit+4):
        if tick>=3:
            yield sum(p*rate((e,m),b) for (e,m,b),p in out.items())
        new = defaultdict(F)
        for (e,m,b),p in out.items():
            attempt = tick==0 or (tick==2 and b and e%2==0)
            for s,q in rest((e-int(attempt),m),eta if tick>=3 else F(0)).items():
                if attempt:
                    new[(*s,1)] += p*q*R
                    new[(*s,0)] += p*q*(1-R)
                else:
                    new[(*s,0 if tick==2 else b)] += p*q
        out = new


def scientific(v):
    return format(float(v),".11g")


def verify(eta,limit=96):
    rows = dispatch((8,8),2,True)
    vals = []
    for n,actual in enumerate(direct(eta,limit)):
        s = score(rows,2,n,eta)
        if s["intact"]!=actual:
            raise ArithmeticError("signed forward comparison")
        vals.append(s)
    pos = [i for i,v in enumerate(vals) if v["net"]>0]
    best = max(pos,key=lambda k:vals[k]["net"]) if pos else None
    return dict(checks=len(vals),wins=len(pos),first=pos[0] if pos else None,last=pos[-1] if pos else None,
                peak=best,points={n:{k:scientific(v) for k,v in row.items()}
                                  for n,row in enumerate(vals) if n in (39,40,41,96,best)})
