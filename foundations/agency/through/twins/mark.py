"""Delayed physical tags. Only the first visits and two later tag records are scored."""
from itertools import product
from math import sqrt
import numpy as np
from .route import crossing,pair,BITS

LABELS = ("live","common","independent","bypass","replay","new","leak_one","leak_both")


def minimum(s):
    return max(abs(s)/4,.5+(abs(s)-2)/(4*sqrt(2)-4))


def visit(label,a,u,m,t,side):
    # Tag the traveling record only. Neither a bypass nor a new source sees the tag.
    if label.startswith("leak"):
        copied = t if side==0 or label=="leak_both" else 0
        return crossing("new",a,u^copied,0,None,0,t)
    return crossing(label,a,u,0,None,m,t)


def experiment(label,loss=0.):
    """Use a fresh independent fair sign in place of each lost tag at the collector."""
    total = raw = 0.
    task = 1
    mass = 0.
    for x,y in product(BITS,repeat=2):
        law = pair(x,y)
        extra = (law if label in ("new","leak_one","leak_both") else
                 {(i,j):.25 for i,j in product(BITS,repeat=2)} if label=="replay" else
                 {(0,0):1.})
        masks = ({(i,i):.5 for i in BITS} if label=="common" else
                 {(i,j):.25 for i,j in product(BITS,repeat=2)} if label=="independent" else
                 {(0,0):1.})
        for ((a,b),p),((u,v),q),((m,n),w),(t,s) in product(
                law.items(),extra.items(),masks.items(),product(BITS,repeat=2)):
            r,done = visit(label,a,u,m,t,0)
            z,last = visit(label,b,v,n,s,1)
            task = min(task,done,last)
            sign = (-1)**(r^z^(x&y))
            weight = p*q*w/4
            mass += weight
            raw += weight*sign
            # Late comparison only. The copy error with loss probability l is l/2.
            for i,j in product(BITS,repeat=2):
                flip = (loss/2 if i else 1-loss/2)*(loss/2 if j else 1-loss/2)
                total += weight*sign*flip*(-1)**(t^s^i^j)
    return dict(tagged=total,raw=raw,mass=mass,task=task)


def scan(k):
    loss = k/32
    results = {m:experiment(m,loss) for m in LABELS}
    expected = sqrt(8)*(1-loss)**2
    discrepancy = 0.
    for key,v in results.items():
        aim = expected if key in ("live","common","leak_both") else 0.
        discrepancy = max(discrepancy,abs(v["tagged"]-aim),abs(v["mass"]-4),1-v["task"])
    return dict(flags=[] if discrepancy<1e-12 else ["tag"],error=discrepancy,loss=loss,
                lower=minimum(results["common"]["tagged"]),results=results)


def optimize(a,b):
    # For each source sign pair integrate both tags on the four response programs.
    def bit(i,x,s):
        return (i>>(2*x+s))&1
    coefs = np.zeros((2,2))
    hits = 0
    worst = 0.
    for x,y in product(BITS,repeat=2):
        hits += (bit(a,x,0)^bit(a,x,1))*(bit(b,y,0)^bit(b,y,1))
        for i,j in product(BITS,repeat=2):
            signed = sum((-1)**(t^s^bit(a,x,i^t)^bit(b,y,j^s)^(x&y))
                         for t,s in product(BITS,repeat=2))/4
            if (i,j)==(0,0):
                coefs[x,y] = signed
            worst = max(worst,abs(signed-(-1)**(i^j)*coefs[x,y]))
    # For a fixed angle of Alice's two unit vectors, each Bob vector can
    # independently align with the appropriate linear combination.
    dots = np.linspace(-1.,1.,129)
    value = sum(np.sqrt(u*u+v*v+2*u*v*dots) for u,v in coefs.T)
    q = float(max(value))
    ns = float(abs(coefs).sum())
    d = hits/4
    return dict(D=d,quantum=q,ns=ns,
                error=max(worst,abs(ns-4*d),minimum(q)-d))


def gates(k):
    rows = [optimize(k,b) for b in range(16)]
    worst = max(r["error"] for r in rows)
    return dict(flags=[] if worst<1e-12 else ["envelope"],error=worst,
                rows=[[x["D"],x["quantum"],x["ns"]] for x in rows])
