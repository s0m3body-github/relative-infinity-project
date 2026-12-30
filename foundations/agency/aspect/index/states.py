"""Waking, dreaming and low gain with a slow memory store and an action-sensation loop."""
import json
from math import pi,sqrt
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
NAME = "agency-index-states-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"states.py":sha(HERE/"states.py")}
MODULES,SIZE,K,BETWEEN = 8,64,8,.25
CORE = MODULES*SIZE
MEM,ETA,MEMORY = 64,1/64,.5
DELAY,SENSE = 24,.5
BURN,WINDOW,TRIALS,NETWORKS = 128,512,1000,3
STRENGTH,DRIVE,SEED,SHORT,LATE = .5,.5,20270101,4,64
# world, write, factor on every coupling. The noise strength is the same in every state.
STATES = {"awake":(1,1,1.),"dream":(0,0,1.),"memory_only":(0,1,1.),"world_only":(1,0,1.),"low_gain":(1,1,.25)}
CANDIDATES = ("beyond_short","late_returns","duration")
DREAM = .1


def build(gain,rng):
    W = np.zeros((CORE,CORE))
    for i in range(CORE):
        home = i//SIZE
        for _ in range(K):
            m = (home+rng.integers(1,MODULES))%MODULES if rng.random()<BETWEEN else home
            W[i,m*SIZE+rng.integers(SIZE)] += rng.normal()*gain/sqrt(K)
    return W,rng.normal(size=(SIZE,SIZE)),rng.normal(size=(MEM,CORE)),rng.normal(size=(CORE,MEM))


def network(state,gain,rng,noise):
    world,write,factor = STATES[state]
    W,A,P,Q = build(gain,rng)
    bias = 1.e-6*rng.normal(size=CORE)
    phase = noise.uniform(0,2*pi,size=(TRIALS,1))
    target = np.zeros(CORE)
    target[:SIZE] = DRIVE
    def step(x,m,buf,z,t):
        h = factor*(x@W.T)+bias+STRENGTH*z+target*np.sin(2*pi*t/32+phase)+factor*MEMORY*(m@Q.T)/sqrt(MEM)
        h[:,:SIZE] += factor*world*SENSE*buf[t%DELAY]
        x = np.where(h>=0,1.,-1.)
        buf[t%DELAY] = x[:,-SIZE:]@A.T/sqrt(SIZE)
        return x,(1-ETA)*m+ETA*write*np.tanh(x@P.T/sqrt(CORE))
    a,m,buf = noise.choice((-1.,1.),size=(TRIALS,CORE)),np.zeros((TRIALS,MEM)),np.zeros((DELAY,TRIALS,SIZE))
    for t in range(BURN):
        a,m = step(a,m,buf,noise.normal(size=(TRIALS,CORE)),t)
    b,mb,bufb = a.copy(),m.copy(),buf.copy()
    rows = np.arange(TRIALS)
    site = noise.integers(CORE,size=TRIALS)
    first,late,duration = np.zeros(TRIALS,int),np.zeros(TRIALS),np.zeros(TRIALS)
    alive = {}
    for t in range(WINDOW):
        za = noise.normal(size=(TRIALS,CORE))
        zb = za.copy()
        if t==0:
            zb[rows,site] *= -1
        a,m = step(a,m,buf,za,BURN+t)
        b,mb = step(b,mb,bufb,zb,BURN+t)
        differ = a!=b
        if t==0:
            used = float(differ[rows,site].mean())
        else:
            back = differ[rows,site]
            first[back&(first==0)] = t
            if t>SHORT:
                duration += t*back
            if t>LATE:
                late += back
        if t in (32,128,WINDOW-1):
            alive[str(t)] = float(differ.any(axis=1).mean())
    out = dict(used=used,returned=float((first>0).mean()),beyond_short=float(np.maximum(0,first-SHORT).mean()),
               late_returns=float(late.mean()),duration=float(duration.mean()))
    out.update({"differs_at_"+k:v for k,v in alive.items()})
    return out


def run(part):
    state,gain = part.split("-")
    nets = [network(state,float(gain),np.random.default_rng([SEED,i]),np.random.default_rng([SEED,i,sum(map(ord,part))]))
            for i in range(NETWORKS)]
    z = {k:float(np.mean([x[k] for x in nets])) for k in nets[0]}
    z.update({k+"_scatter":float(np.std([x[k] for x in nets])) for k in CANDIDATES})
    return z


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    out = {}
    for gain in sorted({p.split("-")[1] for p in rows}):
        for name in CANDIDATES:
            unit = rows[f"awake-{gain}"][name]
            v = {s:(rows[f"{s}-{gain}"][name]/unit if unit else None) for s in STATES}
            ok = unit>0
            out[f"{name}/gain-{gain}"] = dict(unit=unit,values=v,dream_at_most_tenth=bool(ok and v["dream"]<=DREAM),
                                             low_gain_at_most_dream=bool(ok and v["low_gain"]<=max(v["dream"],DREAM)),
                                             meets_anchors=bool(ok and v["dream"]<=DREAM and v["low_gain"]<=DREAM))
    return dict(sources=SOURCES,inputs=ids,anchors=dict(awake=1,dream=DREAM),candidates=out,raw=rows,
                scope="Toy core of eight modules with a slow store and a delayed path from the last module to the first. "
                      "Dreaming closes neither path. memory_only and world_only are readings off the fit, not anchors. "
                      "The delayed path transports a difference without computing on it.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
