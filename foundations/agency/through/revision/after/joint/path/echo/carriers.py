"""What can be read from one, two or three encounters with the same operation?"""
from functools import lru_cache
from math import sqrt,sin,pi
from .. import switch as sw
from ..probe import c,KEYS

G=sw.GATES
PARTS=c.PARTS


def inner(a,b):
    return sum(x.conjugate()*y for x,y in zip(a,b))


def transform(u,x):
    return (u[0]*x[0]+u[1]*x[1],u[2]*x[0]+u[3]*x[1])


def wave(u,n,k):
    # k initial Y-minus eigenstates, then n-k Y-plus. A memory holds k.
    # This construction uses labelled carriers.
    out=[1.]
    for j in range(n):
        v=transform(u,(c.r,(-1j if j<k else 1j)*c.r))
        out=[a*b for a in out for b in v]
    return out


def gain(p):
    def contrast(g,h,z):
        x,r=sw.axis(g,z)
        y,s=sw.axis(h,z)
        return r*s*(x==y)
    return sum(v*contrast(G[i],G[j],z)/16 for i,row in enumerate(p)
               for j,v in enumerate(row) for z in (0,1))


@lru_cache(None)
def identify(n,sine=False):
    # The eight orbit vectors for uniform amplitudes give the readout frame.
    # A sine window instead maximizes the first harmonic on an open chain.
    if n not in (1,2,3):
        raise ValueError(n)
    amplitudes=[sin((k+1)*pi/(n+2)) if sine else 1. for k in range(n+1)]
    norm=sqrt(sum(v*v for v in amplitudes))
    states=[[wave(g,n,k) for k in range(n+1)] for g in G]
    p=[[abs(sum(a*inner(x,y) for a,x,y in zip(amplitudes,A,B))/norm)**2/4
        for B in states] for A in states]
    success=sum(row[i] for i,row in enumerate(p))/8
    return dict(p=p,success=success,contrast=gain(p),remainder=max(abs(sum(row)-1) for row in p))


@lru_cache(None)
def bit(advantage):
    # A local read of the swap flag is correct with probability (1+D)/2.
    # Measure the Bell probe in that guessed basis, recording the gate estimate.
    return [[(1+advantage*(1 if i//4==j//4 else -1))/2*(inner(g,h)/2)**2
             for j,h in enumerate(G)] for i,g in enumerate(G)]


def distance(eta,p,original=None):
    raw=c.device(eta,1.,eta,"keep") if original is None else original
    worst=0.
    for i,op in enumerate(G):
        for z in (0,1):
            weights={}
            for gate,prob in zip(G,p[i]):
                k,s=sw.axis(gate,z)
                weights[k,s]=weights.get((k,s),0.)+prob
            k0,s0=sw.axis(op,z)
            for x,axis,y,R,S,W in KEYS:
                if axis!=z:
                    continue
                actual=sum(prob*raw[x,k,y,R,s*S,W] for (k,s),prob in weights.items())
                ideal=raw[x,k0,y,R,s0*S,W]
                worst=max(worst,abs(actual-ideal))
    return worst


def compare(eta):
    raw=c.device(eta,1.,eta,"keep")
    models=dict(one=identify(1)["p"],two=identify(2)["p"],sine=identify(2,True)["p"],
                three=identify(3)["p"],bit=bit(1.),partial=bit(.5))
    return {key:distance(eta,p,raw) for key,p in models.items()}


def trial(part):
    j=2*int(part)
    return {str(eta):compare(eta) for eta in c.GRID[j:j+2]}


def review(rows):
    results={k:v for row in rows.values() for k,v in row.items()}
    keys=results["0.821"]
    best={k:min(v[k] for v in results.values()) for k in keys}
    worst={k:max(v[k] for v in results.values()) for k in keys}
    assert max(worst["three"],worst["bit"])<1e-10
    return dict(flags=[],points=len(results),best=best,worst=worst,example=keys,
                uniform=[identify(n) for n in (1,2,3)],sine=identify(2,True),
                bit=[gain(bit(v)) for v in (0.,.1,.5,.9,1.)])
