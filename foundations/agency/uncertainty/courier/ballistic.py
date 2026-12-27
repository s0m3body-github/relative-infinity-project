"""Additional body on the selected orbit. No controlled interactions."""
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from quantum.energy_exchange.assembly.memory.transfer import handoff as h, passage

V = h.SPEEDS
X = h.POSITIONS
AXES = "IXYZ"


def cells(v):
    walls = set(X)
    edges,times = h.route()
    for (i,_),t in zip(edges,times):
        walls.add((X[i]+(V[i]-v)*t)%1)
    cuts = sorted(walls)+[F(1)]
    return zip(cuts,cuts[1:])


def route(speed,start):
    x,v = (*X,start),(*V,speed)
    if start%1 in X:
        return None
    hits = []
    for i,j in combinations(range(5),2):
        delta = v[i]-v[j]
        if delta:
            first = (x[j]-x[i])%1 if delta>0 else (x[i]-x[j])%1
            hits.extend(((first+n)/abs(delta),i,j) for n in range(abs(delta)))
    last = {}
    out = []
    for t,i,j in sorted(hits):
        if t in (last.get(i),last.get(j)):
            return None
        last[i] = last[j] = t
        out.append((i,j))
    return tuple(out)


def grid(speed,start):
    # Independent winding test. Enumerate the clock of the faster body in
    # each pair, in integer units of the common launch denominator.
    den = 28*start.denominator
    x = [int(y*den) for y in (*X,start)]
    v = [*V,speed]
    events = []
    for i,j in combinations(range(5),2):
        steps = v[i]-v[j]
        if steps==0:
            continue
        for wrap in range(-abs(steps)-1,abs(steps)+2):
            shift = x[j]-x[i]+wrap*den
            if (0<shift<steps*den or steps*den<shift<0):
                events.append((F(shift,steps*den),i,j))
    return tuple((i,j) for _,i,j in sorted(events))


def local(edges):
    return tuple(tuple(edge for edge in edges if k in edge) for k in range(5))


@lru_cache(maxsize=16384)
def advance(edges,word):
    return passage.push(word,edges)


def frames(edges,meter):
    # Only the two terms odd in the input sign can transmit it. One is
    # absent with an unpolarized pointer.
    entries = [(1,"XIIII")]
    if meter!="I":
        entries.append((1,"XIII"+meter))
    states = []
    for _ in range(12):
        out = []
        for sign,p in entries:
            phase,q = advance(edges,p)
            out.append((sign*phase,q))
        entries = out
        states.append(tuple(entries))
    return states


def read(terms,site,polarity):
    for index,(sign,word) in enumerate(terms):
        if word[site]!="I" and word.count("I")==4:
            return ("+" if sign*(polarity if index else 1)==1 else "-")+word[site]
    return None


def metrics(fr,polarity):
    seen = [read(row,4,polarity) for row in fr]
    a = read(fr[10],1,polarity)=="+X"
    b = read(fr[11],0,polarity)=="+X"
    early = next((t for t,z in enumerate(seen[:10],1) if z),None)
    return dict(early=early,first=a,home=b,both=bool(b and early),
                strong=bool(a and b and early),copy=bool(b and seen[11]),
                triple=bool(a and b and seen[11]),read=seen)
