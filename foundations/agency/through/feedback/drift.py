"""Exact repeated-reading experiments with intervention on the retained state."""
from fractions import Fraction as F
from itertools import product
from math import log
from .lamp import binary,repeat,lamp,mix
from ..photons.depth import circuit

GRID = tuple(F(j,16) for j in range(17))


def specimen(name):
    if name in ("A","B"):
        gate = set(circuit(2,int(name=="B")))
        indices = [sum((s|f) in gate for f in range(16)) for s in range(16)]
    else:
        indices = dict(stored=[0,16],coin=[8],channel=[2,14],rich=list(range(17)))[name]
    return tuple(F(indices.count(k),len(indices)) for k in range(17))


def excess(law):
    # Compare observation rules on actual three-letter histories in nats.
    def score(bits):
        return repeat(bits)-2*sum(w*lamp(bits[:k+1]) for k,w in mix(2))
    return sum(weight*score(bits) for bits,weight in law.items())


def alternator():
    return excess({(0,1,0):F(1,2),(1,0,1):F(1,2)})


def observe(weights,rho):
    """Propagate an unnormalized hidden distribution through physical reads."""
    support = [(p,v) for p,v in zip(GRID,weights) if v]
    def match(v,b):
        moved = sum(v)*(1-rho)
        return [(p if b else 1-p)*(rho*x+prior*moved)
                for x,(p,prior) in zip(v,support)]
    prior = list(map(lambda x:x[1],support))
    def path(seq):
        v = prior
        for b in seq:
            v = match(v,b)
        return sum(v)
    law = {x:path(x) for x in product((0,1),repeat=3)}
    lag = [sum(w for x,w in law.items() if x[0]!=x[j]) for j in (1,2)]
    lag.append(sum(path(x) for x in product((0,1),repeat=4) if x[0]!=x[3]))
    ones = [F(1)]
    v = prior
    for _ in range(17):
        v = match(v,1)
        ones.append(sum(v))
    harmonic = F(0)
    for b in (0,1):
        v = match(prior,b)
        for k in range(1,65):
            v = match(v,1-b)
            harmonic += sum(v)/k
    return dict(lag=lag,ones=ones,excess=excess(law),harmonic=harmonic)


def invert(moments):
    """Average each Lagrange cardinal polynomial over the unknown distribution."""
    out = []
    for z in GRID:
        poly = [F(1)]
        for x in GRID:
            if x!=z:
                poly = [(b-a*x)/(z-x) for a,b in zip(poly+[0],[0]+poly)]
        out.append(sum(v*w for v,w in zip(poly,moments)))
    return tuple(out)


def recover(lag,ones):
    a,b,c = lag
    if b<=a or not 0<c-b<b-a:
        return None
    rho = (c-b)/(b-a)
    moment = [F(1)]
    for n in range(1,17):
        broken = sum(rho**(k-1)*(1-rho)*moment[k]*ones[n-k] for k in range(1,n))
        moment.append((ones[n]-broken)/rho**(n-1))
    return rho,invert(moment)


def forecast(rho,weights):
    runs = [F(1)]
    masses = [sum(v*p**j for p,v in zip(GRID,weights)) for j in range(18)]
    for n in range(1,18):
        runs.append(rho**(n-1)*masses[n]+sum((1-rho)*rho**(k-1)*masses[k]*runs[n-k]
                                             for k in range(1,n)))
    return runs[17]


def scan(name,rho):
    true = specimen(name)
    data = observe(true,rho)
    lag = data["lag"]
    flags = []
    if 6*data["excess"]!=lag[1]-lag[0]:
        flags.append("contrast")
    rec = recover(lag,data["ones"][:17])
    change = None
    if rec is not None:
        if rec!=(rho,true) or forecast(*rec)!=data["ones"][17]:
            flags.append("blind forecast")
        damaged = data["ones"][:17]
        damaged[-1] += F(1,2**60)
        _,w = recover(lag,damaged)
        change = float(sum(abs(x-y) for x,y in zip(w,true))/2)
    elif name!="coin" and 0<rho<1:
        flags.append("missed")
    return dict(flags=flags,name=name,retention=str(rho),lag=list(map(str,lag)),
                observed=float(data["harmonic"])/log(2),excess2=float(data["excess"])/log(2),
                target=sum(float(v)*binary(float(p)) for p,v in zip(GRID,true)),
                recovered=rec is not None,retained=float(rho**15),perturbation=change,
                withheld=str(data["ones"][17]))
