"""A probe goes through the switch, while the actual spin goes around it."""
from itertools import product
from math import cos,sin,pi
from .. import cells as c
from ..cells import d,r,SIGNS,BITS,KEYS,kraus

PARTS=c.PARTS
Y=(0.,-1.,1.,0.)
PAULI=(d.I,Y,d.X,d.Z)
OPS=dict(keep=d.I,flip=Y,X=d.X,Z=d.Z,exchange=d.linear(r,d.Z,r,d.X),
         turn=(cos(pi/8),-sin(pi/8),sin(pi/8),cos(pi/8)),reset=None)
RULES=("direct","spare","pair","classical")


def branches(op):
    if op=="reset":
        return [(p,.25) for p in PAULI]
    return [(OPS[op],1.)]


def pair(op):
    # Entangle the travelling probe with a local blank. Measure the two
    # returned halves in the Bell basis. No access to the chosen label.
    return [sum(w*(sum(x*y for x,y in zip(p,u))/2)**2 for u,w in branches(op))
            for p in PAULI]


def response(op):
    # A single |0> probe and a fixed Z analyzer, or a Bell probe followed
    # by an axis-dependent sign chosen from its local two-bit outcome.
    m=sum(w*(u[0]**2-u[2]**2) for u,w in branches(op))
    codes=((1,1),(-1,-1),(-1,1),(1,-1))
    means=[sum(q*code[z] for q,code in zip(pair(op),codes)) for z in BITS]
    return m,means


def report(table,means):
    return {(x,z,y,R,S,W):sum((1+k*S*means[z])*table[x,z,y,R,k,W]/2 for k in SIGNS)
            for x,z,y,R,S,W in KEYS}


def device(a,m,h,op):
    if op in ("keep","flip","reset"):
        return c.device(a,m,h,op)
    # Analyze the late axis in the incoming spin's basis.
    out=dict.fromkeys(KEYS,0.)
    A=OPS[op]
    inv=A[0],A[2],A[1],A[3]
    for x,z,y in product(BITS,repeat=3):
        analyzer=d.mul(inv,d.mul(c.D[z],A))
        axis=d.linear(r,d.Z,r*(-1)**y,d.X)
        for R,K,W in product(SIGNS,repeat=3):
            phi=d.mul(d.proj(K,analyzer),d.mul(kraus(a,R,c.D[x]),d.proj(W,axis)))
            prob=sum(t*t for t in phi)/2
            mean=K if x!=z else K*(m+K*R*h)/(1+K*R*a)
            for S in SIGNS:
                out[x,z,y,R,S,W]+=prob*(1+S*mean)/2
    return out


def mixture(z,h,op):
    p=z["p"]
    one=device(r,1.,r,op)
    two=device(z["a2"],z["m2"],(h-p*r)/(1-p),op)
    return {k:p*one[k]+(1-p)*two[k] for k in KEYS}


def compare(eta,mode):
    z=c.solve(eta)
    v=z["v"]
    h=eta*dict(source=1.,white=v,readout=v*v)[mode]
    normal=mixture(z,h,"keep")
    saved=c.wiring(normal,"write")
    rows={}
    for op in OPS:
        target=c.noisy(device(eta,1.,eta,op),v,mode)
        m,both=response(op)
        trials=dict(direct=mixture(z,h,op),spare=report(normal,[m,m]),
                    pair=report(normal,both),classical=report(saved,both))
        for t in (target,*trials.values()):
            assert min(t.values())>=-1e-12
            for x,z0,y in product(BITS,repeat=3):
                c.same(sum(t[x,z0,y,R,S,W] for R,S,W in product(SIGNS,repeat=3)),1.)
        rows[op]={k:c.difference(t,target) for k,t in trials.items()}
    return rows


def trial(part):
    j=2*int(part)
    return {str(eta):{mode:compare(eta,mode) for mode in c.MODES} for eta in c.GRID[j:j+2]}


def review(rows):
    results={k:v for row in rows.values() for k,v in row.items()}
    def summary(f):
        return {op:{k:f(z[mode][op][k] for z in results.values() for mode in c.MODES)
                    for k in RULES} for op in OPS}
    worst=summary(max)
    best=summary(min)
    assert max(worst[op]["pair"] for op in OPS if op not in ("turn","exchange"))<1e-10
    assert min(best[op]["pair"] for op in ("turn","exchange"))>.001
    return dict(flags=[],strengths=len(results),best=best,worst=worst,
                example=results["0.821"],probe={op:pair(op) for op in OPS})
