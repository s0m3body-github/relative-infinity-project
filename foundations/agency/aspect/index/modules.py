"""Cut the coupling between modules, remove the input, or remove a forward appendage."""
import json
from math import pi,sqrt
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
NAME = "agency-index-modules-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"modules.py":sha(HERE/"modules.py")}
MODULES,SIZE,K,BETWEEN = 8,64,8,.25
LAYERS,WIDTH,BACK = 4,256,2
CORE = MODULES*SIZE
BURN,WINDOW,TRIALS,NETWORKS = 64,128,1500,3
GAIN,STRENGTH,DRIVE,SEED,SHORT = 1.,.5,.5,20261230,4
CANDIDATES = ("beyond_short","length_breadth","beyond_short_across_modules")
# Ordered constraints from the published brain states. The three thresholds are our choice.
FALL,KEEP,SPARE = .25,.8,(.8,1.25)


def build(cut,appendage,rng):
    n = CORE+(LAYERS*WIDTH if appendage!="none" else 0)
    W = np.zeros((n,n))
    for i in range(CORE):
        home = i//SIZE
        for _ in range(K):
            if rng.random()<BETWEEN:
                other = (home+rng.integers(1,MODULES))%MODULES
                W[i,other*SIZE+rng.integers(SIZE)] += cut*rng.normal()*GAIN/sqrt(K)
            else:
                W[i,home*SIZE+rng.integers(SIZE)] += rng.normal()*GAIN/sqrt(K)
    if appendage!="none":
        for i in range(CORE,n):
            layer = (i-CORE)//WIDTH
            pool = np.arange(CORE) if layer==0 else CORE+(layer-1)*WIDTH+np.arange(WIDTH)
            W[i,rng.choice(pool,K,replace=False)] = rng.normal(size=K)*GAIN/sqrt(K)
        if appendage=="back":
            last = CORE+(LAYERS-1)*WIDTH+np.arange(WIDTH)
            for i in range(CORE):
                W[i,rng.choice(last,BACK,replace=False)] += cut*rng.normal(size=BACK)*GAIN/sqrt(K)
    return W


def network(cut,driven,appendage,rng):
    W = build(cut,appendage,rng)
    n = len(W)
    bias = 1.e-6*rng.normal(size=n)
    phase = rng.uniform(0,2*pi,size=(TRIALS,1))
    target = np.zeros(n)
    target[:SIZE] = DRIVE if driven else 0.
    clock = [0]
    def step(x,noise):
        clock[0] += 1
        return np.where(x@W.T+bias+STRENGTH*noise+target*np.sin(2*pi*clock[0]/32+phase)>=0,1.,-1.)
    a = rng.choice((-1.,1.),size=(TRIALS,n))
    for _ in range(BURN):
        a = step(a,rng.normal(size=(TRIALS,n)))
    b = a.copy()
    rows = np.arange(TRIALS)
    site = rng.integers(n,size=TRIALS)
    first,breadth,span = np.zeros(TRIALS,int),np.zeros(TRIALS),np.zeros(TRIALS)
    touched = np.zeros((TRIALS,n),bool)
    for t in range(WINDOW):
        na = rng.normal(size=(TRIALS,n))
        nb = na.copy()
        if t==0:
            nb[rows,site] *= -1
        clock[0] = BURN+t
        a = step(a,na)
        clock[0] = BURN+t
        b = step(b,nb)
        differ = a!=b
        if t==0:
            used = float(differ[rows,site].mean())
        else:
            home = differ[rows,site]&(first==0)
            if home.any():
                first[home] = t
                breadth[home] = touched[home].sum(axis=1)
                span[home] = (touched[home,:CORE].reshape(-1,MODULES,SIZE).any(axis=2).sum(axis=1)
                              +(touched[home,CORE:].any(axis=1) if n>CORE else 0))
        touched |= differ
    beyond = np.maximum(0,first-SHORT)
    core = site<CORE
    values = dict(beyond_short=beyond,length_breadth=first*breadth,
                  beyond_short_across_modules=beyond*np.maximum(0,span-1))
    out = dict(units=n,used=used,returned=float((first>0).mean()),
               mean_length=float(first[first>0].mean()) if (first>0).any() else None,
               mean_breadth=float(breadth[first>0].mean()) if (first>0).any() else None,
               mean_span=float(span[first>0].mean()) if (first>0).any() else None)
    for k,v in values.items():
        out[k] = float(v.mean())
        out[k+"_core_sites"] = float(v[core].mean())
        out[k+"_appendage_sites"] = float(v[~core].mean()) if (~core).any() else None
    return out


def run(part):
    cut,driven,appendage = part.split("-")
    rng = np.random.default_rng([SEED,sum(map(ord,part))])
    nets = [network(float(cut),driven=="on",appendage,rng) for _ in range(NETWORKS)]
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
            unit = rows["1-on-back"][key]
            v = {p:(z[key]/unit if unit else None) for p,z in rows.items()}
            deep,dream,without = v["0-on-none"]/v["1-on-none"],v["1-off-none"]/v["1-on-none"],v["1-on-none"]
            out[f"{name}/{form}"] = dict(
                unit=unit,values=v,
                coupling_sweep={c:v[f"{c}-on-none"] for c in ("1","0.5","0.25","0.1","0")},
                cut_over_intact=deep,falls_when_cut=bool(deep<=FALL),
                no_input_over_input=dream,survives_without_input=bool(dream>=KEEP),
                without_appendage=without,spares_appendage_loss=bool(SPARE[0]<=without<=SPARE[1]),
                cut_with_appendage=v["0.1-on-back"],blind_appendage=v["1-on-blind"])
            out[f"{name}/{form}"]["meets_all"] = all(out[f"{name}/{form}"][k] for k in
                                                     ("falls_when_cut","survives_without_input","spares_appendage_loss"))
    return dict(sources=SOURCES,inputs=ids,thresholds=dict(fall=FALL,keep=KEEP,spare=SPARE,short=SHORT),
                candidates=out,
                raw={p:{k:z[k] for k in ("units","used","returned","mean_length","mean_breadth","mean_span",*CANDIDATES)}
                     for p,z in rows.items()},
                scope="Toy network of eight modules. The unit is the intact driven network with a returning forward appendage. "
                      "The cut scales only links between modules. Local noise and local links stay unchanged.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
