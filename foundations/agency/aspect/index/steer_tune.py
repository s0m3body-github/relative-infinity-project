"""Can a local rule bring networks of any size to the regime where an open outcome decides the content held?"""
import json
from math import log2,sqrt
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
NAME = "agency-index-steer-tune-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"steer_tune.py":sha(HERE/"steer_tune.py")}
K,TAU,FATIGUE,LEVEL = 8,16,1.,1.
TUNE,RATE,TUNERS,BURN,WINDOW,NETWORKS,SEED,LATE = 3000,.02,32,256,1024,3,20270114,64
LAGS,NEAR = (32,128,511,1023),.5
SIZES,TARGETS,SHARES = (128,256,512,1024,2048),("0.01","0.02","0.04","0.08","0.16"),("0.2","0.5")


def network(n,stored,share,target,rng,noise):
    trials = 300 if n<=512 else 120
    xi = rng.choice((-1.,1.),size=(stored,n))
    H = xi.T@xi/n
    np.fill_diagonal(H,0)
    R = np.zeros((n,n))
    for i in range(n):
        R[i,rng.choice(n,K,replace=False)] = rng.normal(size=K)/sqrt(K)
    W = share*H*sqrt(n/stored)+(1-share)*R
    gain = np.ones(n)
    def step(x,a,z):
        h = gain*(x@W.T)-FATIGUE*a+LEVEL*z+1e-9
        x = np.where(h>=0,1.,-1.)
        return x,a+(x-a)/TAU
    # Each unit raises its own input gain when it flips more often than the target and lowers it when it flips less.
    # A unit that flips too often is ruled by noise; one that never flips is frozen.
    x,a = noise.choice((-1.,1.),size=(TUNERS,n)),np.zeros((TUNERS,n))
    flips = np.zeros(n)
    for t in range(TUNE):
        y,a = step(x,a,noise.normal(size=(TUNERS,n)))
        flips = (y!=x).mean(axis=0)
        gain *= np.exp(RATE*np.sign(flips-target))
        gain = np.clip(gain,.01,100.)
        x = y
    def settle(m):
        x,a = noise.choice((-1.,1.),size=(m,n)),np.zeros((m,n))
        for t in range(BURN):
            x,a = step(x,a,noise.normal(size=(m,n)))
        return x,a
    def held(x):
        o = x@xi.T/n
        return np.abs(o).argmax(axis=1),np.abs(o).max(axis=1)>NEAR
    xa,aa = settle(trials)
    xb,ab,rows,site = xa.copy(),aa.copy(),np.arange(trials),noise.integers(n,size=trials)
    count,index,near,switches,last,flip = np.zeros(trials),{},0.,np.zeros(trials),held(xa)[0],0.
    seen = np.zeros((trials,stored),bool)
    for t in range(WINDOW):
        za = noise.normal(size=(trials,n))
        zb = za.copy()
        if t==0:
            zb[rows,site] *= -1
        ya,aa = step(xa,aa,za)
        xb,ab = step(xb,ab,zb)
        flip += float((ya!=xa).mean())/WINDOW
        xa = ya
        ia,na = held(xa)
        near += float(na.mean())/WINDOW
        switches += na&(ia!=last)
        last = np.where(na,ia,last)
        seen[rows[na],ia[na]] = True
        if t>LATE:
            count += (xa!=xb)[rows,site]
        if t in LAGS:
            ib,nb = held(xb)
            index[t] = float((na&nb&(ia!=ib)).mean())
    x,a = settle(trials)
    label = noise.integers(stored,size=trials)
    cue = 5*n//8
    x[:,:cue] = xi[label,:cue]
    for t in range(32):
        x,a = step(x,a,noise.normal(size=(trials,n)))
    acc = float(((np.abs(x@xi.T)).argmax(axis=1)==label).mean())
    return dict(late_return_count=float(count.mean()),index_decided=float(np.mean(list(index.values()))),index_decided_late=index[LAGS[-1]],
                kept_at_32=log2(stored)*max(0.,(acc-1/stored)/(1-1/stored)),switches=float(switches.mean()),time_near_a_pattern=near,
                patterns_visited=float(seen.sum(axis=1).mean()),flip_rate=flip,mean_gain=float(gain.mean()),
                gain_spread=float(gain.std()/gain.mean()),stored_patterns=float(stored))


def run(part):
    n,mode,share,target = part.split(":")
    n = int(n)
    nets = [network(n,8 if mode=="fixed" else max(2,n//64),float(share),float(target),np.random.default_rng([SEED,i]),
                    np.random.default_rng([SEED,i,sum(map(ord,part))])) for i in range(NETWORKS)]
    return {k:float(np.mean([x[k] for x in nets])) for k in nets[0]}


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    out = {mode:{f"{share}:{target}":{str(n):rows[f"{n}:{mode}:{share}:{target}"] for n in SIZES} for share in SHARES for target in TARGETS}
           for mode in ("fixed","grow")}
    every = {mode:[k for k,z in y.items() if all(v["index_decided_late"]>.01 for v in z.values())] for mode,y in out.items()}
    return dict(sources=SOURCES,inputs=ids,key="starting stored share : target flip rate per unit and step",result=out,
                settings_steering_at_every_size=every,
                scope="Fatigue 1 and noise 1. Each unit adjusts the gain on its own recurrent input from its own flip rate for 3,000 "
                      "steps; the gains are then frozen and the paired-copy reading is taken. The rule reads nothing but the unit's "
                      "own output. The first run at fixed parameters steered only near 512 units.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
