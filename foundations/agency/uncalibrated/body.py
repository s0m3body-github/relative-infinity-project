"""Birth-accounted calibration, followed by two input visits and one choice."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from ..receipts.bridge import transit
from ..drift.latch import live
from .channel import PAIR, R, contrast, likelihood

STARTS = list(product(range(1,9),repeat=2))
HALF = (F(1,2),)*2


def forward(z,pattern,fee):
    """Unconditional surviving mass and expected head starts per birth."""
    row = {z:F(1)}
    paid = F(0)
    for act in pattern:
        price = fee if act=="I" else 0
        nxt = defaultdict(F)
        for state,p in row.items():
            if act=="I" and state[0]>price:
                paid += p
            for t,q in transit(state,price).items():
                nxt[t] += p*q
        row = dict(nxt)
    return row,paid


@lru_cache(None)
def events(z):
    """No marks, first only, second only, opposite, equal. Most recent predicts."""
    k = contrast(PAIR[0])
    levels = tuple(contrast(v,2) for v in PAIR)
    wait = live(z,"-")/2
    out = []
    for mass,bias in [((1-R)**2,(0,0)),(R*(1-R),levels),(R*(1-R),(k,k)),
                      (R**2*(1-k)/2,tuple((k-x)/(1-k) for x in levels)),
                      (R**2*(1+k)/2,tuple((k+x)/(1+k) for x in levels))]:
        delta = tuple(live(z,"O")*(1+R*b)/2-wait for b in bias)
        out.append((mass,wait,delta))
    return out


@lru_cache(None)
def menu(z):
    # Constant contributions plus alternatives where knowing the law could matter.
    row,_ = forward(z,"II",1)
    left = right = F(0)
    switches = defaultdict(F)
    for cell,mass in row.items():
        for p,w,(x,y) in events(cell):
            left += mass*p*w
            right += mass*p*w
            if min(x,y)>=0:
                left += mass*p*x
                right += mass*p*y
            elif max(x,y)>0:
                switches[x,y] += mass*p
    return left,right,tuple(switches.items())


@lru_cache(None)
def table(z):
    l,r,edges = menu(z)
    blind = (l+r)/2+sum(p*max(0,x+y)/2 for (x,y),p in edges)
    oracle = (l+r)/2+sum(p*(max(x,0)+max(y,0))/2 for (x,y),p in edges)
    return blind,oracle


@lru_cache(None)
def records(pattern,register="relative"):
    # Pickups return 0 for an erasure. Relative records erase the global sign.
    rows = defaultdict(lambda:[F(0),F(0)])
    for signs in product(*[(-1,0,1) if ch=="I" else (0,) for ch in pattern]):
        idx = [j for j,s in enumerate(signs) if s]
        x = tuple(signs[j] for j in idx)
        prob = R**len(idx)*(1-R)**(pattern.count("I")-len(idx))
        if register=="relative":
            key = tuple(s*x[0] for s in signs) if idx else ()
        elif register=="delayed":
            key = int(signs[0]*signs[2]>0)
        elif register=="adjacent":
            key = int(signs[0]*signs[1]>0)
        else:
            raise ValueError(register)
        for i,v in enumerate(PAIR):
            rows[key][i] += prob*likelihood(v,idx,x)[0]
    return tuple(tuple(mass) for mass in rows.values())


@lru_cache(None)
def gate(x,y,pattern,register):
    # Same spending fractions per terminal history with independent donor pilot.
    real = donor = F(0)
    for a,b in records(pattern,register):
        if a*x+b*y>0:
            real += (a*x+b*y)/2
            donor += (a+b)*(x+y)/4
    return real,donor


@lru_cache(None)
def posterior(z,pattern,register):
    l,r,edges = menu(z)
    actual = donor = (l+r)/2
    for (x,y),p in edges:
        a,b = gate(x,y,pattern,register)
        actual += p*a
        donor += p*b
    return actual,donor


def pilot_value(z,pattern,fee):
    row,starts = forward(z,pattern,fee)
    vals = defaultdict(F)
    for state,p in row.items():
        blind,oracle = table(state)
        actual,donor = posterior(state,pattern,"relative")
        if not donor<=blind<=actual<=oracle:
            raise ArithmeticError("ordering")
        vals["erased"] += p*blind
        vals["known"] += p*oracle
        vals["intact"] += p*actual
        vals["donor"] += p*donor
        for key in ("adjacent","delayed"):
            vals[key] += p*posterior(state,pattern,key)[0]
    return {key:vals[key] for key in ("intact","known","erased","adjacent","delayed","donor")} | {
        "alive":sum(row.values(),F(0)),"heads":starts}
