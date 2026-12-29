"""The station knows only its two incoming signs. The receiver gets one noisy sign."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from ..receipts.contacts import H, SIGNS, law
from ..receipts.bridge import STATION
from ..odds.finance import encoded

WORDS = tuple(product(SIGNS, repeat=2))
# Equality, double failure, one mismatch orientation and double success.
LOCK = "DMU"
SELECT = "ED"
INPUT = {"E":(1,1), "D":(1,1), "M":(1,-1), "U":(-1,-1)}
BASE = 4096


def channels(b,p=H):
    t = (1-p)/2
    raw = {"D":(t*t,t/2), "U":((1-t)**2,1-3*t/2),
           "M":(t*(1-t),t/2), "E":(1-2*t*(1-t),1-t)}
    return {k:tuple((1-b)/2+b*v for v in x) for k,x in raw.items()}


def kernel(source,target):
    """Output-positive probability after minus or plus. Keep silence."""
    x,y = source
    u,v = target
    if x == y:
        return (u,u) if u == v else None
    d = (v-u)/(y-x)
    lo,hi = u-x*d,u+(1-x)*d
    return (lo,hi) if 0 <= lo <= 1 and 0 <= hi <= 1 else None


@lru_cache(None)
def tickets(p,b,preset):
    worlds = []
    for mode in (0,1):
        outcomes = []
        for (x,y),mass in law(p,mode,preset).items():
            for reply in SIGNS:
                outcomes.append((x,y,reply,mass*(1+reply*b)/2))
        worlds.append(outcomes)
    return worlds


def observed(bits,sent,table):
    u,v = sent
    return tuple(sum((mass for x,y,z,mass in branch
                      if bits[WORDS.index((x*u,y*v))]*z == 1), F(0))
                 for branch in table)


@lru_cache(None)
def returns(b,name):
    if name == "-":
        return ((BASE,BASE),)
    x,y = channels(b)[name]
    rows = ((1-STATION,1-STATION),(STATION*(1-x),STATION*(1-y)),(STATION*x,STATION*y))
    return tuple(tuple(encoded(t,BASE) for t in r) for r in rows)


def check(p,b):
    typed,tape = [tickets(p,b,k) for k in (False,True)]
    c = channels(b,p)
    for k,sent in INPUT.items():
        gate = (1,-1,-1,1) if k == "E" else (1,-1,-1,-1)
        if observed(gate,sent,typed) != c[k]:
            raise ArithmeticError("polarity")
    counts = [0,0]
    for gate in product(SIGNS,repeat=4):
        for sent in WORDS:
            pair = observed(gate,sent,typed)
            if pair != observed(gate,sent,tape):
                raise ArithmeticError("tape")
            for j,key in enumerate(SELECT):
                code = kernel(c[key],pair)
                if code is None:
                    continue
                if tuple((1-z)*code[0]+z*code[1] for z in c[key]) != pair:
                    raise ArithmeticError("kernel")
                counts[j] += 1
                break
            else:
                raise ArithmeticError("missing probe")
    crossed = kernel(c["E"],c["D"]) is None
    if crossed != (0<p<1 and b*(1+2*p)>1) or crossed != bool(counts[1]):
        raise ArithmeticError("threshold")
    if crossed and kernel(c["D"],c["E"]) is not None:
        raise ArithmeticError("reverse simulation")
    return dict(count=sum(counts),crossed=crossed,need_D=counts[1],values=c)
