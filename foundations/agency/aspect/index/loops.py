"""Weight each loop that carries an open outcome by its length. Short loops earn nothing."""
import json
from math import sqrt
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
NAME = "agency-index-loops-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"loops.py":sha(HERE/"loops.py")}
N,K,LAYER,RING = 256,8,32,32
BURN,WINDOW,TRIALS,NETWORKS = 64,128,2000,4
STRENGTH,SEED,SHORT,TOLERANCE = .5,20261230,4,1.e-3
CANDIDATES = ("any_return","length","length_beyond_short","length_times_breadth")


def build(topology,gain,rng):
    W = np.zeros((N,N))
    i = np.arange(N)
    if topology=="self":
        W[i,i] = gain
    elif topology=="pairs":
        W[i,i^1] = gain
    elif topology=="ring":
        W[i,i//RING*RING+(i-1)%RING] = gain
    else:
        for j in range(N):
            if topology=="recurrent":
                cols = rng.choice(N,K,replace=False)
            elif topology=="forward" and j>=LAYER:
                cols = (j//LAYER-1)*LAYER+rng.choice(LAYER,K,replace=False)
            else:
                continue
            W[j,cols] = rng.normal(size=K)*gain/sqrt(K)
    return W


def network(topology,gain,s,rng):
    W = build(topology,gain,rng)
    bias = 1.e-6*rng.normal(size=N)
    def step(x,noise):
        return np.where(x@W.T+bias+s*noise>=0,1.,-1.)
    a = rng.choice((-1.,1.),size=(TRIALS,N))
    for _ in range(BURN):
        a = step(a,rng.normal(size=(TRIALS,N)))
    b = a.copy()
    rows = np.arange(TRIALS)
    site = rng.integers(N,size=TRIALS)
    first = np.zeros(TRIALS,int)          # links travelled before the difference first returns
    breadth = np.zeros(TRIALS)            # distinct units that carried it before that return
    touched = np.zeros((TRIALS,N),bool)
    for t in range(WINDOW):
        na = rng.normal(size=(TRIALS,N))
        nb = na.copy()
        if t==0:
            nb[rows,site] *= -1
        a,b = step(a,na),step(b,nb)
        differ = a!=b
        if t==0:
            used = float(differ[rows,site].mean())
        else:
            home = differ[rows,site]&(first==0)
            first[home] = t
            breadth[home] = touched[home].sum(axis=1)
        touched |= differ
    hist = np.bincount(first,minlength=WINDOW)[:WINDOW]/TRIALS
    hist[0] = 0.
    lengths = np.arange(WINDOW)
    return dict(used=used,histogram=hist.tolist(),
                any_return=float(hist.sum()),length=float(hist@lengths),
                length_beyond_short=float(hist@np.maximum(0,lengths-SHORT)),
                length_times_breadth=float((first*breadth).mean()),
                mean_length_when_returned=float(hist@lengths/hist.sum()) if hist.sum() else None,
                mean_breadth_when_returned=float(breadth[first>0].mean()) if (first>0).any() else None)


def run(part):
    topology,gain,source = part.split("-")
    s = 0. if source=="none" else STRENGTH
    rng = np.random.default_rng([SEED,sum(map(ord,part))])
    nets = [network(topology,float(gain),s,rng) for _ in range(NETWORKS)]
    z = {k:float(np.mean([n[k] for n in nets])) for k in ("used",*CANDIDATES)}
    z["histogram"] = np.mean([n["histogram"] for n in nets],axis=0).tolist()
    for k in ("mean_length_when_returned","mean_breadth_when_returned"):
        v = [n[k] for n in nets if n[k] is not None]
        z[k] = float(np.mean(v)) if v else None
    return z


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    loops = [p for p in rows if p.startswith("recurrent") and p.endswith("open")]
    out = {}
    for name in CANDIDATES:
        ref = max(loops,key=lambda p:rows[p][name])
        unit = rows[ref][name]
        v = {p:z[name]/unit for p,z in rows.items()}
        short = max(v[p] for p in v if p.split("-")[0] in ("self","pairs"))
        out[name] = dict(reference=ref,unit=unit,values=v,
                         short_loops=short,meets_vacuum=bool(short<=TOLERANCE),
                         noiseless_loop=v["recurrent-2-none"],meets_processor=bool(v["recurrent-2-none"]<=TOLERANCE),
                         forward_only=v["forward-2-open"],
                         passing_ring=max(v[p] for p in v if p.startswith("ring")))
    return dict(sources=SOURCES,inputs=ids,tolerance=TOLERANCE,short=SHORT,candidates=out,
                raw={p:{k:z[k] for k in ("used",*CANDIDATES,"mean_length_when_returned","mean_breadth_when_returned")}
                     for p,z in rows.items()},
                scope="Toy networks. The unit is the best noisy recurrent network and no estimate for a brain. "
                      "A ring only passes the difference on. It is an adverse control for length without calculation.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
