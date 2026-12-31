"""Known states on a network that sits where returned open outcomes and kept content coexist."""
import json
from math import log2,pi,sqrt
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
NAME = "agency-index-ridge-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"ridge.py":sha(HERE/"ridge.py")}
N,K,STORED,CUE,SENSES = 512,8,8,320,128
BURN,WINDOW,TRIALS,NETWORKS,SEED,LATE = 128,512,400,3,20270112,64
LAGS,HOLD,NEAR = (8,32,128,511),64,.5
# stored share (None keeps the grid value), noise (None keeps), coupling factor, input from outside, common drive
STATES = {"awake":(None,None,1.,1,0.),"dream":(None,None,1.,0,0.),"sedated":(None,None,.5,1,0.),"deep":(None,None,.25,1,0.),
          "seizure":(None,None,1.,1,3.),"noiseless":(None,0.,1.,1,0.),"random_links":(0.,None,1.,1,0.),"rigid_store":(1.,None,1.,1,0.),
          "rigid_noiseless":(1.,0.,1.,1,0.)}
TIERS = {"awake":3,"dream":3,"sedated":2,"deep":1,"seizure":1,"noiseless":0,"random_links":0,"rigid_noiseless":0}
READINGS = ("late_return_count","kept_bits","returns_times_kept","content_decided","content_decided_late","patterns_visited")


def network(state,share,level,gain,rng,noise):
    s_share,s_level,factor,outside,drive = STATES[state]
    share = share if s_share is None else s_share
    level = level if s_level is None else s_level
    xi = rng.choice((-1.,1.),size=(STORED,N))
    H = xi.T@xi/N
    np.fill_diagonal(H,0)
    R = np.zeros((N,N))
    for i in range(N):
        R[i,rng.choice(N,K,replace=False)] = rng.normal(size=K)/sqrt(K)
    W = share*H*sqrt(N/STORED)+(1-share)*R
    def stepper(trials):
        shown = noise.integers(STORED,size=(WINDOW+BURN)//HOLD+2)[:,None]*np.ones(trials,int)   # the outside shows one pattern to all
        shown = (shown+noise.integers(STORED,size=(1,trials)))%STORED                         # and each trial its own sequence
        def step(x,z,t):
            h = factor*(x@W.T)+level*z+drive*np.sin(2*pi*t/8)+1e-9
            if outside:
                h[:,:SENSES] += gain*factor*xi[shown[t//HOLD],:SENSES]
            return np.where(h>=0,1.,-1.)
        return step
    def settle(trials):
        step = stepper(trials)
        a = noise.choice((-1.,1.),size=(trials,N))
        for t in range(BURN):
            a = step(a,noise.normal(size=(trials,N)),t)
        return step,a
    bits = lambda acc:log2(STORED)*max(0.,(acc-1/STORED)/(1-1/STORED))
    # One open outcome reversed. Does it return, and does it decide which stored content the system later holds?
    step,a = settle(TRIALS)
    b,rows,site = a.copy(),np.arange(TRIALS),noise.integers(N,size=TRIALS)
    count,decided = np.zeros(TRIALS),{}
    for t in range(WINDOW):
        za = noise.normal(size=(TRIALS,N))
        zb = za.copy()
        if t==0:
            zb[rows,site] *= -1
        a,b = step(a,za,BURN+t),step(b,zb,BURN+t)
        if t>LATE:
            count += (a!=b)[rows,site]
        if t in LAGS:
            oa,ob = a@xi.T/N,b@xi.T/N
            ia,ib = np.abs(oa).argmax(axis=1),np.abs(ob).argmax(axis=1)
            both = (np.abs(oa).max(axis=1)>NEAR)&(np.abs(ob).max(axis=1)>NEAR)
            differ = (ia!=ib)|(np.sign(oa[rows,ia])!=np.sign(ob[rows,ib]))
            decided[t] = float((both&differ).mean())
    # A cued stored pattern, named later from the overlaps.
    step,a = settle(TRIALS)
    label = noise.integers(STORED,size=TRIALS)
    a[:,:CUE] = xi[label,:CUE]
    kept = {}
    for t in range(1,WINDOW):
        a = step(a,noise.normal(size=(TRIALS,N)),BURN+t)
        if t in LAGS:
            kept[t] = bits(float(((a@xi.T).argmax(axis=1)==label).mean()))
    # Repertoire of a free run.
    step,a = settle(64)
    near = np.zeros((64,STORED),bool)
    for t in range(WINDOW):
        a = step(a,noise.normal(size=(64,N)),BURN+t)
        near |= np.abs(a@xi.T)/N>NEAR
    k = float(np.mean(list(kept.values())))
    return dict(late_return_count=float(count.mean()),kept_bits=k,kept_bits_late=kept[LAGS[-1]],returns_times_kept=float(count.mean())*k,
                content_decided=float(np.mean(list(decided.values()))),content_decided_late=decided[LAGS[-1]],
                patterns_visited=float(near.sum(axis=1).mean()),**{f"decided_at_{t}":v for t,v in decided.items()},
                **{f"kept_at_{t}":v for t,v in kept.items()})


def run(part):
    state,share,level,gain = part.split(":")
    nets = [network(state,float(share),float(level),float(gain),np.random.default_rng([SEED,i]),np.random.default_rng([SEED,i,sum(map(ord,part))]))
            for i in range(NETWORKS)]
    return {k:float(np.mean([x[k] for x in nets])) for k in nets[0]}


def tau(x,y):
    c = d = tx = ty = 0
    for i in range(len(x)):
        for j in range(i):
            a,b = np.sign(x[i]-x[j]),np.sign(y[i]-y[j])
            if a and b:
                c,d = c+(a==b),d+(a!=b)
            elif a:
                ty += 1
            elif b:
                tx += 1
    return float((c-d)/sqrt((c+d+tx)*(c+d+ty))) if (c+d+tx)*(c+d+ty) else None


GAINS = ("0.05","0.1","0.25","0.5")


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    out = {}
    for point in sorted({":".join(p.split(":")[1:3]) for p in rows}):
        for gain in GAINS:
            table = {s:rows[f"{s}:{point}:{gain}"] for s in STATES if s!="dream"}
            table["dream"] = rows[f"awake:{point}:0"]
            awake = table["awake"]
            rel = {s:{r:(z[r]/awake[r] if awake[r] else None) for r in READINGS} for s,z in table.items()}
            known = list(TIERS)
            order = {r:tau([TIERS[s] for s in known],[round((rel[s][r] or 0.)/.05) for s in known]) for r in READINGS}
            out[f"{point}:{gain}"] = dict(relative_to_awake=rel,awake={r:awake[r] for r in READINGS},rank_agreement_with_tiers=order)
    mean = {g:{r:float(np.mean([z["rank_agreement_with_tiers"][r] or 0. for k,z in out.items() if k.endswith(":"+g)])) for r in READINGS}
            for g in GAINS}
    return dict(sources=SOURCES,inputs=ids,fit="fit-3",key="stored share : noise : strength of outside input",by_point=out,
                mean_rank_agreement_by_input=mean,tiers=TIERS,raw=rows,
                superseded="28680dcba77742d9b9737f946e9bd833 used full-strength outside input, which pinned the awake network.",
                scope="512 threshold units mixing eight stored patterns with random links at three ridge points. The outside shows a "
                      "stored pattern to a quarter of the units at the stated strength. Dream is the awake network with strength 0. "
                      "Sedated and deep scale every coupling. Content decided: both paired copies are near a stored pattern and the "
                      "patterns differ. The fit-3 anchor asks a dream with a self to exceed half of waking.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
