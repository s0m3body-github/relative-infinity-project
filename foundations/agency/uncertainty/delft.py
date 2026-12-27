"""One tail event with an exactly uniform setting string. Fixed sample size."""
from fractions import Fraction as F
from itertools import product
from math import comb, log2
from ...local_dynamics.entanglement import bell


def base(n, k):
    if not 1 <= k <= n:
        raise ValueError("Nontrivial event required")
    return F(sum(comb(n,j)*3**j for j in range(k,n+1)), 4**n)


def price(p, q):
    if not 0 < p < 1 or not 0 <= q <= 1:
        raise ValueError("Invalid probabilities")
    if q <= p:
        return 0.
    return sum(float(x)*log2(x/y) for x,y in ((q,p),(1-q,1-p)) if x)


def allowed(plus):
    """The key is the single losing question. Each answer reads one setting."""
    out = {}
    for a0,a1,b0,b1 in product((-1,1), repeat=4):
        x, y = (a0,a1), (b0,b1)
        loses = [2*a+b for a,b in product(range(2),repeat=2)
                 if x[a]*y[b]!=bell.sign(a,b,plus)]
        if len(loses)==1:
            out[loses[0]] = (x,y)
    return out


TARGETS = (F(1,20), F(1,2), F(1))


def exhaust(n, k):
    """Tally joint cells through local outputs first. Reweight afterwards."""
    w = list(product(range(4), repeat=n))
    size = len(w)
    p = base(n,k)
    flags = []
    tabs = [allowed(0), allowed(1)]
    for phase in (0,1):
        kept = []
        for hidden in w:
            # Alternate the public herald convention.
            schedule = [(i+phase)%2 for i in range(n)]
            actions = [tabs[h][j] for h,j in zip(schedule,hidden)]
            row = []
            for z in w:
                wins = 0
                for (x,y),j,h in zip(actions,z,schedule):
                    a,b = divmod(j,2)
                    wins += x[a]*y[b]==bell.sign(a,b,h)
                row.append(wins>=k)
            kept.append(row)
        counts = [sum(row) for row in kept]
        columns = list(map(sum,zip(*kept)))
        if set(counts+columns)!={p*size}:
            flags.append(["unweighted",phase])
        for requested in TARGETS:
            q = max(requested,p)
            yes, no = q/p, (1-q)/(1-p)
            if any(h*yes+(size-h)*no!=size for h in counts+columns):
                flags.append(["marginal",phase,str(q)])
            hits = sum(counts)
            if hits*yes/size**2!=q:
                flags.append(["score",phase,str(q)])
            cost = sum(float(mass*ratio)*log2(ratio) for mass,ratio in
                       ((hits,yes),(size**2-hits,no)) if ratio)/size**2
            if abs(cost-price(p,requested))>1e-13:
                flags.append(["information",phase,str(q)])
    return dict(n=n,k=k,cells=2*size**2,base=str(p),flags=flags)
