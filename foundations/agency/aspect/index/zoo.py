"""Read the loop index off different wiring plans, and off coarser descriptions of the same system."""
import json
from math import pi,sqrt
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
NAME = "agency-index-zoo-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"zoo.py":sha(HERE/"zoo.py")}
SIZE,MODULES,K,BETWEEN = 64,8,8,.25
SENSE,DELAY = .5,24
BURN,WINDOW,TRIALS,NETWORKS = 128,512,600,3
STRENGTH,DRIVE,SEED,SHORT,LATE = .5,.5,20270105,4,64
BLOCKS = (1,4,16,64)
PLANS = ("cortex","chain","ring","lattice","forward","layer_loop","random_302","random_64","sampled_stack","cortex_rare_noise")
# world path, factor on every coupling
STATES = {"awake":(1,1.),"low":(1,.25),"isolated":(0,1.)}
RARE = 8


def build(plan,gain,rng):
    n = dict(random_302=302,random_64=64).get(plan,SIZE*MODULES)
    W,noisy = np.zeros((n,n)),np.ones(n)
    w = lambda size=None:rng.normal(size=size)*gain/sqrt(K)
    for i in range(n):
        home = i//SIZE
        if plan in ("cortex","cortex_rare_noise","chain"):
            for _ in range(K):
                m = home
                if rng.random()<BETWEEN:
                    m = (home+rng.choice((-1,1)))%MODULES if plan=="chain" else (home+rng.integers(1,MODULES))%MODULES
                W[i,m*SIZE+rng.integers(SIZE)] += w()
        elif plan=="ring":
            for _ in range(K):
                W[i,(i+rng.choice((-1,1))*rng.integers(1,9))%n] += w()
        elif plan=="lattice":
            r,c = divmod(i,32)
            for _ in range(K):
                dr,dc = rng.integers(-2,3),rng.integers(-2,3)
                if dr or dc:
                    W[i,((r+dr)%16)*32+(c+dc)%32] += w()
        elif plan in ("forward","layer_loop","sampled_stack"):
            source = home-1 if home else (MODULES-1 if plan!="forward" else None)
            if source is not None:
                W[i,source*SIZE+rng.choice(SIZE,K,replace=False)] = w(K)
        else:
            W[i,rng.choice(n,K,replace=False)] = w(K)
    if plan=="sampled_stack":
        noisy[:-SIZE] = 0
    if plan=="cortex_rare_noise":
        noisy[:] = 0
        noisy[rng.choice(n,RARE,replace=False)] = 1
    return W,noisy


def network(plan,state,gain,rng,noise):
    world,factor = STATES[state]
    W,noisy = build(plan,gain,rng)
    n = len(W)
    io = min(SIZE,n//4)
    A = rng.normal(size=(io,io))
    bias = 1.e-6*rng.normal(size=n)
    phase = noise.uniform(0,2*pi,size=(TRIALS,1))
    target = np.zeros(n)
    target[:io] = DRIVE
    def step(x,buf,z,t):
        h = factor*(x@W.T)+bias+noisy*STRENGTH*z+target*np.sin(2*pi*t/32+phase)
        h[:,:io] += factor*world*SENSE*buf[t%DELAY]
        x = np.where(h>=0,1.,-1.)
        buf[t%DELAY] = x[:,-io:]@A.T/sqrt(io)
        return x
    a,buf = noise.choice((-1.,1.),size=(TRIALS,n)),np.zeros((DELAY,TRIALS,io))
    for t in range(BURN):
        a = step(a,buf,noise.normal(size=(TRIALS,n)),t)
    b,bufb = a.copy(),buf.copy()
    rows = np.arange(TRIALS)
    site = noise.choice(np.flatnonzero(noisy),TRIALS)
    blocks = [k for k in BLOCKS if n%k==0]
    used,duration,won = {k:0. for k in blocks},{k:np.zeros(TRIALS) for k in blocks},{k:np.zeros(TRIALS,bool) for k in blocks}
    for t in range(WINDOW):
        za = noise.normal(size=(TRIALS,n))
        zb = za.copy()
        if t==0:
            zb[rows,site] *= -1
        a,b = step(a,buf,za,BURN+t),step(b,bufb,zb,BURN+t)
        for k in blocks:
            if k==1:
                back = (a!=b)[rows,site]
            else:
                sa,sb = np.sign(a.reshape(TRIALS,n//k,k).sum(axis=2)),np.sign(b.reshape(TRIALS,n//k,k).sum(axis=2))
                back = (sa!=sb)[rows,site//k]
            if t==0:
                used[k] = float(back.mean())
            if t>SHORT:
                duration[k] += t*back
            if t>LATE:
                won[k] |= back
    out = dict(units=float(n),noisy_share=float(noisy.mean()))
    for k in blocks:
        out.update({f"used_{k}":used[k],f"duration_{k}":float(duration[k].mean()),f"won_{k}":float(won[k].mean())})
    return out


def run(part):
    plan,state,gain = part.split(":")
    nets = [network(plan,state,float(gain),np.random.default_rng([SEED,i,PLANS.index(plan)]),
                    np.random.default_rng([SEED,i,sum(map(ord,part))])) for i in range(NETWORKS)]
    return {k:float(np.mean([x[k] for x in nets])) for k in nets[0]}


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    out = {}
    for gain in sorted({p.split(":")[2] for p in rows},key=float):
        unit = rows[f"cortex:awake:{gain}"]
        table = {}
        for plan in PLANS:
            z = {s:rows[f"{plan}:{s}:{gain}"] for s in STATES}
            a = z["awake"]
            source = a["noisy_share"]*a["used_1"]/(unit["noisy_share"]*unit["used_1"])
            per = a["duration_1"]/unit["duration_1"]
            table[plan] = dict(units=a["units"],share_of_updates_decided_by_an_open_outcome=source,per_open_outcome=per,
                               product=source*per,won=a["won_1"],
                               low_over_awake=z["low"]["duration_1"]/a["duration_1"] if a["duration_1"] else None,
                               isolated_over_awake=z["isolated"]["duration_1"]/a["duration_1"] if a["duration_1"] else None,
                               coarse={str(k):dict(used=a[f"used_{k}"],per_open_outcome=a[f"duration_{k}"]/unit[f"duration_{k}"]
                                                   if unit.get(f"duration_{k}") else None,won=a[f"won_{k}"])
                                       for k in BLOCKS if f"used_{k}" in a})
        out[gain] = table
    return dict(sources=SOURCES,inputs=ids,fit="readings off the form, no anchors outside the human brain",
                unit="modular recurrent plan, awake, same gain, single units",by_core_gain=out,raw=rows,
                scope="Ten wiring plans of threshold units with one delayed path from the last units to the first. No store. "
                      "The plans are caricatures and model no species. sampled_stack has noise only in its last layer, which feeds the first. "
                      "cortex_rare_noise has noise in 8 of 512 units. Coarse readings follow one flipped unit outcome through the "
                      "majority state of blocks of 4, 16 and 64 units.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
