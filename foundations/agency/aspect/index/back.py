"""After the module that received a chance event is reset to its undisturbed course, does the event come back to it through the others?"""
import json
from math import sqrt
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
NAME = "agency-index-back-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"back.py":sha(HERE/"back.py")}
UNITS,STORED,K,TAU,FATIGUE,LEVEL,SHARE,TARGET,NEAR = 256,8,8,16,1.,1.,.5,.16,.5
TUNE,RATE,TUNERS,TRIALS,BURN,ERASE = 3000,.02,24,48,1024,512
AFTER = (16,64,256,1024,2048,3583)   # steps after the reset
# modules, wiring, total strength of the links a module receives, module that receives the event.
# ring: each module is driven by the one before it and the last drives the first. chain: the same with that one link removed.
# pairs: separate loops of two. both: a ring driven from both sides. all: every module drives every other.
# lasso: modules 0 to 7 form a line that feeds a ring made of modules 8 to 15.
CASES = {f"ring_{c}":(c,"ring",.3,0) for c in (4,8,16,32,64)}
CASES.update({"chain_16":(16,"chain",.3,0),"chain_16_mid":(16,"chain",.3,8),"pairs_16":(16,"pairs",.3,0),"pairs_64":(64,"pairs",.3,0),
              "both_16":(16,"both",.3,0),"all_16":(16,"all",.3,0),"all_32":(32,"all",.3,0),
              "lasso_line":(16,"lasso",.3,0),"lasso_ring":(16,"lasso",.3,8)})
# Written before the run, at the last lag. (0) By construction the event cannot come back in chain_16, chain_16_mid and
# lasso_line: exactly zero, a check of the code. (1) In the ring of 16 the reset module differs again at least half as often
# as the same module without a reset. (2) That return in the ring of 64 is at least half the return in the ring of 4.
# (3) Modules decided times return grows at least fourfold from the ring of 4 to the ring of 64, and separate loops of two
# stay below half of the ring of 16.
FORECAST = dict(returned_share=.5,long_over_short=.5,product_growth=4.,pairs_share=.5)


def sources(count,shape):
    if shape=="ring":
        return [[(a-1)%count] for a in range(count)]
    if shape=="chain":
        return [[]]+[[a-1] for a in range(1,count)]
    if shape=="pairs":
        return [[a^1] for a in range(count)]
    if shape=="both":
        return [[(a-1)%count,(a+1)%count] for a in range(count)]
    if shape=="lasso":
        half = count//2
        return [[]]+[[a-1] for a in range(1,half)]+[[half-1,count-1]]+[[a-1] for a in range(half+1,count)]
    return [[b for b in range(count) if b!=a] for a in range(count)]


def network(count,shape,link,origin,rng,noise):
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
    per = {"both":2,"all":count-1}.get(shape,1)   # one strength per link in ring, chain, pairs and lasso
    links = [(a,b,(link*SHARE*scale/per*(xi[a].T@xi[b][rng.permutation(STORED)])).astype(np.float32))
             for a,row in enumerate(sources(count,shape)) for b in row]
    inside_t = np.ascontiguousarray(inside.transpose(0,2,1))
    gain = np.ones((count,UNITS),np.float32)
    def step(x,a,z):
        h = np.matmul(x.transpose(1,0,2),inside_t).transpose(1,0,2)
        for target,source,M in links:
            h[:,target] += x[:,source]@M.T
        h = gain*h-FATIGUE*a+LEVEL*z+1e-9
        y = np.where(h>=0,1.,-1.).astype(np.float32)
        return y,a+(y-a)/TAU
    size = lambda trials:(trials,count,UNITS)
    x,a = noise.choice((-1.,1.),size=size(TUNERS)).astype(np.float32),np.zeros(size(TUNERS),np.float32)
    for t in range(TUNE):
        y,a = step(x,a,noise.standard_normal(size(TUNERS),dtype=np.float32))
        gain = np.clip(gain*np.exp(RATE*np.sign((y!=x).mean(axis=0)-TARGET)),.01,100.).astype(np.float32)
        x = y
    def held(x):
        o = np.einsum("tmu,mpu->tmp",x,xi)/UNITS
        return np.abs(o).argmax(axis=2),np.abs(o).max(axis=2)>NEAR
    xa,aa = noise.choice((-1.,1.),size=size(TRIALS)).astype(np.float32),np.zeros(size(TRIALS),np.float32)
    for t in range(BURN):
        xa,aa = step(xa,aa,noise.standard_normal(size(TRIALS),dtype=np.float32))
    # A undisturbed; B with the event and a reset of the origin; D with the event and no reset; C under unrelated noise
    xb,ab,xc,ac = xa.copy(),aa.copy(),xa.copy(),aa.copy()
    xb[np.arange(TRIALS),origin,noise.integers(UNITS,size=TRIALS)] *= -1
    keys = ("reach","origin","units_origin")
    out = {f"{k}_{w}":[] for k in keys for w in ("reset","kept")}
    out.update(unrelated=[],unrelated_origin=[])
    def read(xa,xb,w):
        (ia,na),(ib,nb) = held(xa),held(xb)
        d = na&nb&(ia!=ib)
        out[f"reach_{w}"].append(float(d.sum(axis=1).mean()))
        out[f"origin_{w}"].append(float(d[:,origin].mean()))
        out[f"units_origin_{w}"].append(float((xa[:,origin]!=xb[:,origin]).mean()))
    marks = {ERASE-1}|{ERASE+s for s in AFTER}
    for t in range(ERASE+AFTER[-1]+1):
        if t==ERASE:
            xd,ad = xb.copy(),ab.copy()
            xb[:,origin],ab[:,origin] = xa[:,origin],aa[:,origin]
        za = noise.standard_normal(size(TRIALS),dtype=np.float32)
        xa,aa = step(xa,aa,za)
        xb,ab = step(xb,ab,za)
        if t>=ERASE:
            xd,ad = step(xd,ad,za)
        xc,ac = step(xc,ac,noise.standard_normal(size(TRIALS),dtype=np.float32))
        if t in marks:
            read(xa,xb,"reset")
            read(xa,xd if t>=ERASE else xb,"kept")
            (ia,na),(ic,nc) = held(xa),held(xc)
            d = na&nc&(ia!=ic)
            out["unrelated"].append(float(d.sum(axis=1).mean()))
            out["unrelated_origin"].append(float(d[:,origin].mean()))
    return out


def run(part):
    seed,case = part.split(":")
    count,shape,link,origin = CASES[case]
    nets = [network(count,shape,link,origin,np.random.default_rng([20271200+int(seed),i,count]),np.random.default_rng([20271200+int(seed),i,sum(map(ord,part))]))
            for i in range(2)]
    return {k:np.mean([x[k] for x in nets],axis=0).tolist() for k in nets[0]}


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    out = {}
    for case,(count,shape,link,origin) in CASES.items():
        mine = [r for p,r in rows.items() if p.split(":")[1]==case]
        z = {k:np.mean([r[k] for r in mine],axis=0).tolist() for k in mine[0]}
        back = z["origin_reset"][-1]/max(z["unrelated_origin"][-1],1e-6)
        z.update(modules=count,wiring=shape,link=link,origin=origin,returned=back,decided_times_returned=z["reach_kept"][-1]*back,
                 largest_units_after_reset=max(max(r["units_origin_reset"][1:]) for r in mine))
        out[case] = z
    ring = lambda c,k:out[f"ring_{c}"][k]
    checks = dict(exact_zero={c:out[c]["largest_units_after_reset"] for c in ("chain_16","chain_16_mid","lasso_line")},
                  returned_share_of_kept=ring(16,"origin_reset")[-1]/max(ring(16,"origin_kept")[-1],1e-6),
                  long_over_short=ring(64,"returned")/max(ring(4,"returned"),1e-6),
                  product_growth=ring(64,"decided_times_returned")/max(ring(4,"decided_times_returned"),1e-6),
                  pairs_share=out["pairs_16"]["decided_times_returned"]/max(ring(16,"decided_times_returned"),1e-6))
    checks["forecast_met"] = dict(zero=max(checks["exact_zero"].values())==0,
                                  returned=checks["returned_share_of_kept"]>=FORECAST["returned_share"],
                                  length=checks["long_over_short"]>=FORECAST["long_over_short"],
                                  product=checks["product_growth"]>=FORECAST["product_growth"] and checks["pairs_share"]<FORECAST["pairs_share"])
    return dict(sources=SOURCES,inputs=ids,marks=[ERASE-1]+[ERASE+s for s in AFTER],result=out,checks=checks,forecast=FORECAST,
                scope="Self-tuned modules of 256 units and eight patterns, noise 1. One unit of the origin module is reversed; 512 steps "
                      "later the origin module is reset to its state in the undisturbed copy, and both copies continue under identical "
                      "noise. Reset: with that reset. Kept: without it. Reach: modules holding a different pattern. Origin: the same "
                      "for the origin module. Returned: origin after the reset at the last lag, as a share of what unrelated noise "
                      "gives there. First entry of each series is the step before the reset. Three seeds of two networks, 48 trials.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
