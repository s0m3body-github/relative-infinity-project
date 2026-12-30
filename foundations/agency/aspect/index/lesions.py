"""Apply a hemisphere removal, a callosal cut, a hub lesion, low gain and a seizure to one network."""
import json
from math import pi,sqrt
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
NAME = "agency-index-lesions-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"lesions.py":sha(HERE/"lesions.py")}
MODULES,HALF,SIZE,K,BETWEEN,CROSS = 8,4,64,8,.25,.5
HUB,HUBIN = 64,2
CORE = MODULES*SIZE
N = CORE+HUB
BURN,WINDOW,TRIALS,NETWORKS = 64,128,1500,3
GAIN,STRENGTH,DRIVE,SEED,SHORT = 1.,.5,.5,20261231,4
CANDIDATES = ("beyond_short","length_breadth","beyond_short_across_modules","returns_across_modules")
# Clinical readings as ordered constraints. Both thresholds are our choice.
PRESERVED,ABOLISHED = ("hemisphere","callosal"),("hub","gain-0.1","seizure-3")
KEEP,FALL = .5,.25


def build(rng):
    W,kind = np.zeros((N,N)),np.zeros((N,N),np.int8)
    for i in range(CORE):
        home = i//SIZE
        side = home//HALF
        for _ in range(K):
            r = rng.random()
            if r<BETWEEN*CROSS:
                m,k = (1-side)*HALF+rng.integers(HALF),3
            elif r<BETWEEN:
                m,k = side*HALF+(home%HALF+rng.integers(1,HALF))%HALF,2
            else:
                m,k = home,1
            j = m*SIZE+rng.integers(SIZE)
            W[i,j] += rng.normal()*GAIN/sqrt(K)
            kind[i,j] = k
        js = CORE+rng.choice(HUB,HUBIN,replace=False)
        W[i,js] = rng.normal(size=HUBIN)*GAIN/sqrt(K)
        kind[i,js] = 4
    for i in range(CORE,N):
        js = rng.choice(CORE,K,replace=False)
        W[i,js] = rng.normal(size=K)*GAIN/sqrt(K)
        kind[i,js] = 4
    return W,kind


def lesion(part,W,kind):
    W = W.copy()
    alive = np.ones(N,bool)
    seizure = 0.
    if part in ("hemisphere",):
        alive[HALF*SIZE:CORE] = False
    if part in ("callosal","callosal+hub"):
        W[kind==3] = 0
    if part in ("hub","callosal+hub"):
        alive[CORE:] = False
    if part=="local":
        W[kind>1] = 0
    if part.startswith("gain-"):
        W *= float(part[5:])
    if part.startswith("seizure-"):
        seizure = float(part[8:])
    W[~alive] = 0
    W[:,~alive] = 0
    return W,alive,seizure


def network(part,W,kind,rng):
    W,alive,seizure = lesion(part,W,kind)
    bias = 1.e-6*rng.normal(size=N)
    phase = rng.uniform(0,2*pi,size=(TRIALS,1))
    target = np.zeros(N)
    target[:SIZE] = DRIVE
    if seizure:
        target[:CORE] = seizure
    def step(x,noise,t):
        return alive*np.where(x@W.T+bias+STRENGTH*noise+target*np.sin(2*pi*t/32+phase)>=0,1.,-1.)
    a = alive*rng.choice((-1.,1.),size=(TRIALS,N))
    for t in range(BURN):
        a = step(a,rng.normal(size=(TRIALS,N)),t)
    b = a.copy()
    rows = np.arange(TRIALS)
    site = rng.choice(np.flatnonzero(alive),TRIALS)
    first,breadth,span,late = np.zeros(TRIALS,int),np.zeros(TRIALS),np.zeros(TRIALS),np.zeros(TRIALS)
    touched = np.zeros((TRIALS,N),bool)
    reach = lambda z:z[:,:CORE].reshape(-1,MODULES,SIZE).any(axis=2).sum(axis=1)+z[:,CORE:].any(axis=1)
    for t in range(WINDOW):
        na = rng.normal(size=(TRIALS,N))
        nb = na.copy()
        if t==0:
            nb[rows,site] *= -1
        a,b = step(a,na,BURN+t),step(b,nb,BURN+t)
        differ = a!=b
        if t==0:
            used = float(differ[rows,site].mean())
        else:
            back = differ[rows,site]
            home = back&(first==0)
            if home.any():
                first[home] = t
                breadth[home] = touched[home].sum(axis=1)
                span[home] = reach(touched[home])
            if t>SHORT:
                late += back
        touched |= differ
    beyond = np.maximum(0,first-SHORT)
    values = dict(beyond_short=beyond,length_breadth=first*breadth,
                  beyond_short_across_modules=beyond*np.maximum(0,span-1),
                  returns_across_modules=late*np.maximum(0,reach(touched)-1))
    got = first>0
    out = dict(units=int(alive.sum()),used=used,returned=float(got.mean()),
               mean_length=float(first[got].mean()) if got.any() else None,
               mean_breadth=float(breadth[got].mean()) if got.any() else None,
               mean_span=float(span[got].mean()) if got.any() else None,
               mean_late_returns=float(late.mean()))
    out.update({k:float(v.mean()) for k,v in values.items()})
    return out


def run(part):
    nets = []
    for i in range(NETWORKS):
        W,kind = build(np.random.default_rng([SEED,i]))
        nets.append(network(part,W,kind,np.random.default_rng([SEED,i,sum(map(ord,part))])))
    z = {}
    for k in nets[0]:
        v = [x[k] for x in nets if x[k] is not None]
        z[k] = float(np.mean(v)) if v else None
    for k in CANDIDATES:
        z[k+"_total"] = z[k]*z["units"]
        z[k+"_scatter"] = float(np.std([x[k] for x in nets]))
    return z


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    out = {}
    for name in CANDIDATES:
        for form,key in (("per_unit",name),("summed",name+"_total")):
            unit = rows["intact"][key]
            v = {p:(z[key]/unit if unit else None) for p,z in rows.items()}
            keeps = {p:bool(v[p]>=KEEP) for p in PRESERVED}
            falls = {p:bool(v[p]<=FALL) for p in ABOLISHED}
            out[f"{name}/{form}"] = dict(unit=unit,values=v,preserved=keeps,abolished=falls,
                                         meets_all=all(keeps.values()) and all(falls.values()))
    return dict(sources=SOURCES,inputs=ids,thresholds=dict(keep=KEEP,fall=FALL,short=SHORT),candidates=out,
                raw={p:{k:z[k] for k in ("units","used","returned","mean_length","mean_breadth","mean_span",
                                         "mean_late_returns",*CANDIDATES)} for p,z in rows.items()},
                scope="Toy network of two hemispheres of four modules with a reciprocally connected hub. Every lesion is applied "
                      "to the same three networks. The unit is the intact network. Clinical readings enter as ordered constraints.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
