"""Sample the angular conic of the adjoint-square gradient before any work tests."""
from itertools import product,permutations
import json
from pathlib import Path
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from .. import links,combined as c

HERE = Path(__file__).resolve().parent
RECIPE = HERE.parents[5]/"rip_queue/recipes/world-isotropy-survey-run.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = ("protocol.md","test_survey.py","survey.py","../rotation/flux/isolated/drive/placement_results.json")
SOURCES = {**{f"../{k}":v for k,v in c.SOURCES.items()},**{k:sha(HERE/k) for k in FILES},
           "survey":sha(RECIPE)}
KEYS = np.array([t for t in product(range(6),repeat=3)
                 if 0<sum(t)<=5 and t[0]>=t[1]>=t[2]])
MULT = np.array([len(set(permutations(k)))*2**np.count_nonzero(k) for k in KEYS])
R2 = (KEYS**2).sum(axis=1)
COEF = MULT*(sum(KEYS.T**4)-3*sum((KEYS.T*np.roll(KEYS.T,1,axis=0))**2))/(18*R2)


def factors(p):
    x = p[...,0] if p.ndim>1 else p[0]
    P = p.sum(axis=-1)
    Q = (p*p).sum(axis=-1)
    return np.stack((1+x/24,-P,P*P,Q,x*P,x*x),axis=-1)


def matrices():
    p = 4*np.sin(np.pi*np.arange(12)/12)**2
    cart = np.stack(np.meshgrid(p,p,p,indexing="ij"),axis=-1)
    m = np.zeros((12,12,12,6,6))
    for j in range(3):
        F = factors(np.roll(cart,-j,axis=-1))
        m -= cart[...,j,None,None]*F[...,None]*F[...,None,:]
    return np.fft.ifftn(m,axes=(0,1,2)).real[tuple(KEYS.T)]


MATRIX = matrices()
A = np.einsum("i,ijk->jk",COEF,MATRIX)


def old():
    return np.array([1.,c.ALPHA+1/24,0.,0.,0.,0.])


def rule(b,d,y):
    return np.stack(np.broadcast_arrays(1.,b,d,-b/12-5*y/22,-b/24-5*y/11,3/640+y/2),axis=-1)


def bonds(v):
    return np.einsum("...i,kij,...j->...k",v,MATRIX,v,optimize=True)


def angular(v):
    return np.einsum("...i,ij,...j->...",v,A,v)


def roots(b,y):
    v = rule(b,0.,y)
    a,t,u = A[2,2],v@(A[2]+A[:,2]),angular(v)
    if abs(a)<1.e-12:
        return [-u/t]
    disc = t*t-4*a*u
    r = np.sqrt(np.where(disc>=0,disc,np.nan))
    return [(-t-r)/(2*a),(-t+r)/(2*a)]


def band(v):
    grid = np.stack(np.meshgrid(*([np.linspace(0,4,25)]*3),indexing="ij"),axis=-1)
    filt = np.stack([factors(np.roll(grid,-i,axis=-1))@v for i in range(3)],axis=-1)
    mx = float(np.max(np.sum(grid*filt**2,axis=-1)))
    return dict(minimum=float(filt.min()),peak=mx,geometry=mx*40*v[1]/3,old=mx*c.SIGMA**2)


def search(index):
    y = index/2000
    values = np.arange(1024,25601)/40960
    total = positive = corners = 0
    best = None
    samples = []
    cube = np.array(list(product((0.,4.),repeat=3)))
    for roots0 in roots(values,y):
        mask = np.isfinite(roots0)
        if not mask.any():
            continue
        v = rule(values[mask],roots0[mask],y)
        r = bonds(v)
        cost = r.min(axis=1)
        total += len(v)
        positive += int((cost>=-1.e-13).sum())
        def entry(i):
            return dict(v=v[i].tolist(),minimum=float(cost[i]),where=KEYS[np.argmin(r[i])].tolist(),
                        angular=float(angular(v[i])))
        x = entry(np.argmax(cost))
        if best is None or x["minimum"]>best["minimum"]:
            best = x
        filt = v@factors(cube).T
        valid = (cost>=-1.e-13)&(filt.min(axis=1)>0)
        corners += int(sum(valid))
        if valid.any():
            for i in sorted(set([np.where(valid)[0][0],np.where(valid)[0][-1],
                                np.argmax(np.where(valid,cost,-np.inf))])):
                samples.append(dict(entry(i),band=band(v[i])))
    if best:
        best.update(band=band(np.array(best["v"])))
    return dict(total=total,positive=positive,corners=corners,best=best,samples=samples)


def run(key):
    if key=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_survey")
        z = unittest.TextTestRunner(verbosity=2).run(suite)
        return dict(ok=z.wasSuccessful(),tests=z.testsRun)
    j = int(key)
    return {str(i):search(i) for i in range(j,min(j+5,161))}


def score():
    data,ids = collect("world-isotropy-survey-run",GRID,lambda z:z["sources"]==SOURCES)
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] else ["tests"]
    rows = {k:v for name in GRID["part"][1:] for k,v in data[name,]["row"].items()}
    if sorted(map(int,rows))!=list(range(-160,161)):
        flags.append("missing grids")
    counts = {k:sum(z[k] for z in rows.values()) for k in ("total","positive","corners")}
    top = sorted([z["best"] for z in rows.values() if z["best"]],
                 key=lambda r:-r["minimum"])[:5]
    ok = [s for z in rows.values() for s in z["samples"]
          if s["band"]["minimum"]>0 and s["band"]["geometry"]<4]
    return dict(sources=SOURCES,inputs=ids,tests=tests,flags=flags,counts=counts,top=top,
                accepted=len(ok),samples=sorted(ok,key=lambda r:-r["minimum"])[:5],
                keys=KEYS.tolist(),angular=A.tolist(),rows=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        fail = not z.get("ok",True)
    else:
        z = score()
        evidence("summary",z)
        fail = bool(z["flags"])
    verdict("gap" if fail else "diagnostic")
