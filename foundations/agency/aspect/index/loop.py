"""Does a chance event last longer and decide more when the modules form a closed loop than when the same modules form an open line?"""
import json
from math import sqrt
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
NAME = "agency-index-loop-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"loop.py":sha(HERE/"loop.py")}
UNITS,STORED,K,TAU,FATIGUE,LEVEL,SHARE,TARGET,NEAR = 256,8,8,16,1.,1.,.5,.16,.5
TUNE,RATE,TUNERS,TRIALS,BURN = 3000,.02,24,48,256
LAGS = (16,32,64,128,256,512,1024,2048,4095)
# modules, wiring, total strength of the links a module receives.
# ring: each module is driven by the one before it and the last drives the first. chain: the same with that one link removed.
# pairs: the modules form separate loops of two. both: a ring driven from both sides. all: every module drives every other.
CASES = {f"{s}_{c}":(c,s,.3) for s in ("ring","chain") for c in (4,8,16,32,64)}
CASES.update({"pairs_16":(16,"pairs",.3),"pairs_64":(64,"pairs",.3),"both_16":(16,"both",.3),"all_16":(16,"all",.3),
              "ring_16_strong":(16,"ring",1.),"chain_16_strong":(16,"chain",1.)})
# Written before the run, all at the last lag. (1) At 16 modules the open line keeps less than half of the modules decided that
# the closed ring keeps. (2) The module that received the event differs at least twice as often in the ring as in the line.
# (3) In the ring the modules decided grow at least fourfold from 4 to 64 modules. Separate loops of two cannot exceed two
# modules by construction; their value is reported as the case of many short loops.
FORECAST = dict(line_share=.5,origin_ratio=2.,ring_growth=4.)


def sources(count,shape):
    """For each module, the modules that drive it."""
    if shape=="ring":
        return [[(a-1)%count] for a in range(count)]
    if shape=="chain":
        return [[]]+[[a-1] for a in range(1,count)]
    if shape=="pairs":
        return [[a^1] for a in range(count)]
    if shape=="both":
        return [[(a-1)%count,(a+1)%count] for a in range(count)]
    return [[b for b in range(count) if b!=a] for a in range(count)]


def network(count,shape,link,rng,noise):
    xi = rng.choice((-1.,1.),size=(count,STORED,UNITS)).astype(np.float32)
    scale = sqrt(UNITS/STORED)/UNITS
    inside = np.zeros((count,UNITS,UNITS),np.float32)
    for a in range(count):
        H = xi[a].T@xi[a]*scale
        np.fill_diagonal(H,0)
        R = np.zeros((UNITS,UNITS),np.float32)
        for i in range(UNITS):
            R[i,rng.choice(UNITS,K,replace=False)] = rng.normal(size=K)/sqrt(K)
        inside[a] = SHARE*H+(1-SHARE)*R
    src = sources(count,shape)
    # the ring and the chain use the same strength per link, so they differ in one link only
    per = {"both":2,"all":count-1}.get(shape,1)
    links = [(a,b,(link*SHARE*scale/per*(xi[a].T@xi[b][rng.permutation(STORED)])).astype(np.float32)) for a in range(count) for b in src[a]]
    inside_t = np.ascontiguousarray(inside.transpose(0,2,1))
    gain = np.ones((count,UNITS),np.float32)
    def step(x,a,z):
        # x: trials, modules, units
        h = np.matmul(x.transpose(1,0,2),inside_t).transpose(1,0,2)
        for t,s,M in links:
            h[:,t] += x[:,s]@M.T
        h = gain*h-FATIGUE*a+LEVEL*z+1e-9
        y = np.where(h>=0,1.,-1.).astype(np.float32)
        return y,a+(y-a)/TAU
    shape3 = lambda trials:(trials,count,UNITS)
    x,a = noise.choice((-1.,1.),size=shape3(TUNERS)).astype(np.float32),np.zeros(shape3(TUNERS),np.float32)
    for t in range(TUNE):
        y,a = step(x,a,noise.standard_normal(shape3(TUNERS),dtype=np.float32))
        gain = np.clip(gain*np.exp(RATE*np.sign((y!=x).mean(axis=0)-TARGET)),.01,100.).astype(np.float32)
        x = y
    def held(x):
        o = np.einsum("tmu,mpu->tmp",x,xi)/UNITS
        return np.abs(o).argmax(axis=2),np.abs(o).max(axis=2)>NEAR
    xa,aa = noise.choice((-1.,1.),size=shape3(TRIALS)).astype(np.float32),np.zeros(shape3(TRIALS),np.float32)
    for t in range(BURN):
        xa,aa = step(xa,aa,noise.standard_normal(shape3(TRIALS),dtype=np.float32))
    xb,ab,xc,ac = xa.copy(),aa.copy(),xa.copy(),aa.copy()
    xb[np.arange(TRIALS),0,noise.integers(UNITS,size=TRIALS)] *= -1   # one reversed unit in module 0; otherwise the same noise as A
    out = dict(reach=[],unrelated=[],origin=[],units=[],profile=[],near=[])
    for t in range(LAGS[-1]+1):
        za = noise.standard_normal(shape3(TRIALS),dtype=np.float32)
        xa,aa = step(xa,aa,za)
        xb,ab = step(xb,ab,za)
        xc,ac = step(xc,ac,noise.standard_normal(shape3(TRIALS),dtype=np.float32))   # unrelated noise
        if t in LAGS:
            (ia,na),(ib,nb),(ic,nc) = held(xa),held(xb),held(xc)
            d = na&nb&(ia!=ib)
            out["reach"].append(float(d.sum(axis=1).mean()))
            out["unrelated"].append(float((na&nc&(ia!=ic)).sum(axis=1).mean()))
            out["origin"].append(float(d[:,0].mean()))
            out["units"].append(float((xa!=xb).mean()))
            out["profile"].append(d.mean(axis=0).tolist())
            out["near"].append(float(na.mean()))
    out["mean_gain"] = float(gain.mean())
    return out


def run(part):
    seed,case = part.split(":")
    count,shape,link = CASES[case]
    nets = [network(count,shape,link,np.random.default_rng([20271100+int(seed),i,count]),np.random.default_rng([20271100+int(seed),i,sum(map(ord,part))]))
            for i in range(2)]
    return {k:np.mean([x[k] for x in nets],axis=0).tolist() for k in nets[0]}


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    out = {}
    for case,(count,shape,link) in CASES.items():
        mine = [r for p,r in rows.items() if p.split(":")[1]==case]
        z = {k:np.mean([r[k] for r in mine],axis=0).tolist() for k in mine[0]}
        z.update(modules=count,wiring=shape,link=link,reach_per_network=[r["reach"][-1] for r in mine])
        out[case] = z
    last = lambda c,k="reach":out[c][k][-1]
    checks = dict(line_share_of_ring={c:last(f"chain_{c}")/max(last(f"ring_{c}"),1e-6) for c in (4,8,16,32,64)},
                  origin_ring_over_line={c:last(f"ring_{c}","origin")/max(last(f"chain_{c}","origin"),1e-6) for c in (4,8,16,32,64)},
                  ring_growth=last("ring_64")/max(last("ring_4"),1e-6))
    checks["forecast_met"] = dict(line=checks["line_share_of_ring"][16]<FORECAST["line_share"],
                                  origin=checks["origin_ring_over_line"][16]>=FORECAST["origin_ratio"],
                                  growth=checks["ring_growth"]>=FORECAST["ring_growth"])
    return dict(sources=SOURCES,inputs=ids,lags=list(LAGS),result=out,checks=checks,forecast=FORECAST,
                scope="Self-tuned modules of 256 units and eight patterns, noise 1, wired as a closed ring, an open line, separate "
                      "loops of two, a ring driven from both sides, or all to all. Reach: modules in which the held pattern differs "
                      "after one unit in module 0 is reversed, under identical noise. Origin: the same for module 0 alone. Units: "
                      "share of all units that differ. Profile: share of trials in which each module differs. Unrelated: modules "
                      "differing under unrelated noise. Three seeds of two networks, 48 trials each.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
