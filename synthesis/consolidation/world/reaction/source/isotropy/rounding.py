"""Diagnose the 192-cell point control before changing the mechanical comparison."""
from collections import Counter
import json
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import free as f

m,t,HERE = f.m,f.t,f.HERE
NAME = "world-isotropy-rounding-run"
RECIPE = HERE.parents[5]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = ("free_results.json","rounding.py","test_rounding.py","../links.py")
SOURCES = {**f.SOURCES,**{k:sha(HERE/k) for k in FILES},"rounding":sha(RECIPE)}
DATA = json.loads((HERE/FILES[0]).read_bytes())
CASE = "192-0-product-old-axis-quarter-0"


def archives():
    return (json.loads((HERE/f.FILES[-1]).read_bytes())["rows"][CASE],
            DATA["rows"]["old-"+CASE][:15])


def coarse():
    out = {}
    for key,u in DATA["stability"].items():
        model,n,w,shape,pl,axis,step,index = key.split("-")
        if w!="0" and u[0]!="ok":
            assert step=="native" and model in m.NAMES and n=="32" and u[0]=="step"
            margin = 1-(t.OMEGA/(2*int(n)*m.clock(model,step)))**2
            out[key] = [margin,u[1],*u[4:]]
    return out


def point(kind,n):
    if kind=="archive":
        return t.modes(n,0,"product","old",m.c.ALPHA)
    if kind=="matched":
        lam,b = m.bank("old",n,0,"product",1,("old",))
        return lam,b["first"],b["old"]
    if kind in ("frequency","weights"):
        a,b = point("archive",n),point("matched",n)
        return (b[0],*a[1:]) if kind=="frequency" else (a[0],*b[1:])
    dtype = np.longdouble if kind=="extended" else np.float64
    i,j,k,mult = t.indices(n)
    pi = np.arccos(dtype(-1))
    p = 4*np.sin(np.arange(n//2+1,dtype=dtype)*pi/n)**2
    x,y,z = p[i],p[j],p[k]
    alpha = dtype(m.c.ALPHA)
    P = x+y+z
    def S(q,u,v):
        if kind=="ordered":
            return t.links.factor(q,P,alpha)
        if kind=="sum":
            return 1-(alpha+1/24)*P+q/24
        return 1-(alpha+dtype(1)/24)*(q+u+v)+q/24
    u,v,r = [n*n*q*S(q,a,b)**2 for q,a,b in ((x,y,z),(y,x,z),(z,x,y))]
    lam = u+v+r
    for g in (u,v,r):
        g[1:] /= lam[1:]
    base = 2*pi*mult.astype(dtype)
    base[0] = 0.
    return lam,base*(1+u*u+v*v+r*r)/4,base*((r+u*v)+(v+u*r)+(u+v*r))/3


def precision(modes,n):
    # Positive launch only. Direct long-double modal recurrence including
    # acceleration memory and mixed field. Omit the same interaction term.
    lam,d,o = modes
    T = np.longdouble
    count,dt = 2*n,1/T(4*n)
    mass,omega = T(t.r.MASSES[0]),T(t.OMEGA)
    weight = np.array([d,o,np.sqrt(d*o)])
    prev,now = np.zeros_like(lam),np.ones_like(lam)
    op = 2-dt**2*lam
    k = np.zeros((3,count+1),dtype=T)
    for j in range(1,count+1):
        k[:,j] = weight@now
        prev,now = now,op*now-prev
    inertia = mass-k[:2,1]
    tail = 2*k[:2,1:-1]-k[:2,2:]-k[:2,:-2]
    q,v = np.array([1.,0.],dtype=T),np.zeros(2,dtype=T)
    acc = np.zeros((count,2),dtype=T)
    total,peak = T(0),T(0)
    def cross(x,y):
        return x[0]*y[1]-x[1]*y[0]
    for j in range(count):
        force = -mass*omega**2*q
        if not j:
            force[1] += mass*omega/dt
        else:
            force -= np.sum(tail[:,:j]*acc[j-1::-1].T,axis=1)
        acc[j] = force/inertia
        v += dt*acc[j]
        mix = dt**2*(k[2,1:j+1]@acc[:j][::-1])
        total += dt*cross(mix,acc[j])/(mass*omega)
        peak = max(peak,abs(cross(q,v)/omega+total-1))
        q += dt*v
    return float(peak)


def run(key):
    if key=="tests":
        tests = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_rounding")
        z = unittest.TextTestRunner(verbosity=2).run(tests)
        return dict(ok=z.wasSuccessful(),tests=z.testsRun)
    modes = point(key,192)
    diff = [float(max(abs(x-y))) for x,y in zip(modes,point("archive",192))]
    if key=="extended":
        return dict(delta=diff,omit=precision(modes,192),bits=int(np.finfo(np.longdouble).nmant))
    z = t.response(modes,192,4,t.r.MASSES[0],paths=True)
    ref = t.reference(0,"product",48)*t.OMEGA**4/(5*t.r.MASSES[0])
    row = f.describe(z,ref)[:15]
    return dict(delta=diff,omit=row[9],row=row,errors=z["error"])


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] else ["tests"]
    rows = {k:data[k,]["row"] for k in GRID["part"] if k!="tests"}
    for key,prior in zip(("archive","matched"),archives()):
        err = max(abs(np.asarray(rows[key]["row"])-prior))
        rows[key]["replay"] = float(err)
        if err>1.e-10:
            flags.append(key)
    if rows["extended"]["bits"]<=52:
        flags.append("precision")
    counts = Counter(DATA["excluded"].values())
    changes = {}
    for k,row in DATA["rows"].items():
        a = k.split("-")
        if a[0]!="full" or a[2]=="0" or a[6]=="native" or a[5]!="axis":
            continue
        old = DATA["rows"]["old-"+k.split("-",1)[1]]
        for j in (0,14,15):
            if row[j] is None or old[j] is None:
                continue
            tag = "-".join((a[3],a[4],a[6],a[7],DATA["columns"][j]))
            block = changes.setdefault(tag,dict(smaller=0,larger=0,tied=0))
            target = row[2] if j==0 else 0.
            delta = abs(row[j]-target)-abs(old[j]-target)
            block["smaller" if delta < -1.e-10 else "larger" if delta>1.e-10 else "tied"] += 1
    return dict(sources=SOURCES,inputs=ids,tests=tests,flags=flags,rows=rows,coarse=coarse(),
                accepted=len(DATA["rows"]),excluded=counts,changes=changes,
                residuals={k:z["omit"]-rows["extended"]["omit"] for k,z in rows.items()})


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
