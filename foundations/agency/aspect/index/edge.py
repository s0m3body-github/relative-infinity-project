"""Between a system that keeps its inputs and one that amplifies its open outcomes: is there a regime that does both?"""
import json
from math import log2,sqrt
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
NAME = "agency-index-edge-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"edge.py":sha(HERE/"edge.py")}
N,K,STORED,CUE = 512,8,8,320       # a cue on 64 units could not move a settled state and read chance everywhere
BURN,WINDOW,TRIALS,NETWORKS,SEED,LATE = 128,512,400,3,20270111,64
LAGS = (8,32,128,511)


def network(stored,noise_level,rng,noise):
    """Threshold units whose coupling mixes stored patterns (share `stored`) with random sparse links."""
    xi = rng.choice((-1.,1.),size=(STORED,N))
    H = xi.T@xi/N
    np.fill_diagonal(H,0)
    R = np.zeros((N,N))
    for i in range(N):
        R[i,rng.choice(N,K,replace=False)] = rng.normal(size=K)/sqrt(K)
    W = stored*H*sqrt(N/STORED)+(1-stored)*R          # both parts give unit input variance on a random state
    step = lambda x,z:np.where(x@W.T+noise_level*z+1e-9>=0,1.,-1.)
    # Open outcomes: paired copies, one noise sign reversed.
    a = noise.choice((-1.,1.),size=(TRIALS,N))
    for t in range(BURN):
        a = step(a,noise.normal(size=(TRIALS,N)))
    b,rows,site = a.copy(),np.arange(TRIALS),noise.integers(N,size=TRIALS)
    used,count,won,spread = 0.,np.zeros(TRIALS),np.zeros(TRIALS,bool),0.
    for t in range(WINDOW):
        za = noise.normal(size=(TRIALS,N))
        zb = za.copy()
        if t==0:
            zb[rows,site] *= -1
        a,b = step(a,za),step(b,zb)
        back = (a!=b)[rows,site]
        if t==0:
            used = float(back.mean())
        if t>LATE:
            count += back
            won |= back
    spread = float((a!=b).mean())
    # Kept inputs: a stored pattern is forced on CUE units of a settled state and named later from the overlaps.
    a = noise.choice((-1.,1.),size=(TRIALS,N))
    for t in range(BURN):
        a = step(a,noise.normal(size=(TRIALS,N)))
    label = noise.integers(STORED,size=TRIALS)
    a[:,:CUE] = xi[label,:CUE]
    kept = {}
    for t in range(1,WINDOW):
        a = step(a,noise.normal(size=(TRIALS,N)))
        if t in LAGS:
            kept[t] = float(((a@xi.T).argmax(axis=1)==label).mean())
    # Distinct states visited: how many of the stored patterns a free run comes near, as a crude repertoire.
    a = noise.choice((-1.,1.),size=(64,N))
    near = np.zeros((64,STORED),bool)
    for t in range(BURN+WINDOW):
        a = step(a,noise.normal(size=(64,N)))
        if t>=BURN:
            near |= np.abs(a@xi.T)/N>.5
    bits = lambda acc:log2(STORED)*max(0.,(acc-1/STORED)/(1-1/STORED))
    return dict(used=used,late_return_count=float(count.mean()),surviving_fraction=float(won.mean()),spread_at_end=spread,
                kept_bits=float(np.mean([bits(v) for v in kept.values()])),kept_bits_late=bits(kept[LAGS[-1]]),
                patterns_visited=float(near.sum(axis=1).mean()),**{f"kept_accuracy_at_{t}":v for t,v in kept.items()})


def run(part):
    stored,level = map(float,part.split(":"))
    nets = [network(stored,level,np.random.default_rng([SEED,i]),np.random.default_rng([SEED,i,sum(map(ord,part))])) for i in range(NETWORKS)]
    return {k:float(np.mean([x[k] for x in nets])) for k in nets[0]}


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    top = max(z["late_return_count"] for z in rows.values()) or 1.
    table = {p:dict(returns=z["late_return_count"]/top,kept=z["kept_bits"]/log2(STORED),kept_late=z["kept_bits_late"]/log2(STORED),
                    both=z["late_return_count"]/top*z["kept_bits"]/log2(STORED),
                    both_late=z["late_return_count"]/top*z["kept_bits_late"]/log2(STORED),
                    patterns_visited=z["patterns_visited"],spread=z["spread_at_end"]) for p,z in rows.items()}
    best = max(table,key=lambda p:table[p]["both_late"])
    return dict(sources=SOURCES,inputs=ids,key="stored share : noise level",table=table,largest_product=dict(point=best,**table[best]),raw=rows,
                scope="512 threshold units with eight stored patterns mixed with random sparse links. Returns are divided by the largest "
                      "value on the grid and kept inputs by three bits. The product is one candidate for an index that asks for both. "
                      "The reader of kept inputs knows the stored patterns.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
