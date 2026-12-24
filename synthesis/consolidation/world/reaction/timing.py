"""An unfitted time step derived from the modal measure and source derivative."""
from fractions import Fraction as F
from itertools import product
import json
from math import ceil, pi, tau
from pathlib import Path
import sys
import unittest

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import emitter as e

HERE = Path(__file__).parent
FILES = ("step.md","timing.py","test_step.py","emitter.py","lattice.py","emission.json")
SOURCES = {k:sha(HERE/k) for k in FILES}
STENCILS = ("faces","middle","corners")
WIDTHS = (4,5,7,8)
GRID = dict(part=["tests",*(f"{key}-{n}-{b}" for key,n,b in product(STENCILS,e.RES,WIDTHS))])


def step2(name):
    return sum(s*w for s,w in enumerate(e.m.TABLES[name],1))/3


def bound(name):
    return dict(faces=F(5),middle=F(9,2),corners=F(4))[name]


def power(cosine,f):
    # Evaluate the finite autocorrelation even when there is no midpoint sample.
    coeff = np.correlate(f,f,mode="full")[len(f)-1:]
    x = 2*cosine
    b = np.zeros_like(x)
    c = b.copy()
    for v in coeff[:0:-1]:
        a = x*b
        a -= c
        a += 2*v
        c,b = b,a
    return cosine*b-c+coeff[0]


def measure(name,n,den,sigma):
    dt = sigma/n
    w,lam,g = e.m.symbols(name,n)
    margin = 4-sigma**2*float(lam.max())
    if margin < -1.e-12:
        raise ValueError("unstable")
    lam *= n*n
    g **= 2
    norm = g+g.swapaxes(0,1)+g.swapaxes(0,2)
    silent = norm<(1.e-12*n)**2
    norm[silent] = 1.
    g /= norm
    g **= 2
    S = g+g.swapaxes(0,1)+g.swapaxes(0,2)
    del norm,g
    f = np.array([e.m.drive(i*dt*den/4,"pulse")[0] for i in range(ceil(1/(den*dt))+1)])
    scale = (tau*den)**6/(10*den)*sum((c*k**3/128)**2 for k,c in enumerate((-56,28,-8,1),1))
    v = power(1-.5*dt**2*lam,f)
    v *= lam
    v *= lam
    v *= pi*dt**2/scale
    w.fill(2.)
    w[[0,-1]] = 1.
    v *= w[:,None,None]
    v *= w[None,:,None]
    v *= w[None,None,:]
    # Tiny signed negative powers can arise from cancellation. Retain them.
    noise = -float(np.minimum(v,0).sum())
    ambiguous = float(abs(v[silent]).sum())
    v[silent] = 0.
    diagonal = float(np.sum(v*(1+S))/4)
    other = float(np.sum(v*(3-S))/6)
    return dict(diagonal=diagonal,off_diagonal=other,negative=noise,undefined=ambiguous,
                signed_errors=[diagonal-1,other-1],margin=margin,dt=dt,sigma=sigma)


def run(part):
    if part=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_step")
        z = unittest.TextTestRunner().run(suite)
        return dict(ok=z.wasSuccessful(),tests=z.testsRun)
    name,n,b = part.split("-")
    n,b = int(n),int(b)
    prior = json.loads((HERE/"emission.json").read_bytes())["grid"]
    base = prior[f"{name}-{n}-2-{b}"] if b in (4,8) else measure(name,n,b,.5)
    return dict(matched=measure(name,n,b,float(step2(name))**.5),base=base,
                strict=bound(name)*step2(name)<4)


def score():
    data,ids = e.collect("world-time-run",GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    tests = rows.pop("tests")
    flags = [] if tests["ok"] else ["tests"]
    groups = {}
    def metric(r):
        return max(map(abs,r["signed_errors"]))+r["undefined"]+r.get("negative",0)
    for name,b in product(STENCILS,WIDTHS):
        group = [rows[f"{name}-{n}-{b}"] for n in e.RES]
        a,c = [[metric(z[k]) for z in group] for k in ("matched","base")]
        key = f"{name}-{b}"
        groups[key] = dict(matched=a,base=c,strict=group[0]["strict"],
                           negative=[z["matched"]["negative"] for z in group])
        if group[0]["strict"] and any(x>=y for x,y in zip(a[-2:],c[-2:],strict=True)):
            flags.append(key)
    return dict(sources=SOURCES,inputs=ids,flags=flags,tests=tests,groups=groups,
                resolutions=e.RES,grid=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        z = run(part)
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=z))
        verdict("gap" if part=="tests" and not z["ok"] else "diagnostic")
    else:
        z = score()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
