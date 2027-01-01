"""How often does a linked network decide, how much at once, and does either change with the number of modules?"""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.agency.aspect.index import wake

HERE = Path(__file__).parent
NAME = "agency-index-tempo-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"tempo.py":sha(HERE/"tempo.py"),"wake.py":sha(HERE/"wake.py")}
TRIALS,BURN,WINDOW,BIN = 48,256,1024,16
LAGS = (2,4,8,16,32,64,128,256,512,1023)
UNITS = wake.UNITS
# modules, strength of the links between them
CASES = {"count_8":(8,.3),"count_16":(16,.3),"count_32":(32,.3),"count_64":(64,.3),"link_0":(16,0.),"link_0.1":(16,.1),"link_1":(16,1.)}
# Written before the run. (1) The time for half of the held content to be replaced stays within a factor 2 from 8 to 64 modules.
# (2) Changes of pattern are bunched across modules when linked (variance over mean of the changes per 16 steps above 2 at every
# count) and not without links (below 1.5). (3) The modules one reversed unit decides grow at least fourfold from 8 to 64 modules.
# Together: the network decides at a fixed tempo and decides more at once as it grows.
FORECAST = dict(lifetime_factor=2.,bunched=2.,unbunched=1.5,reach_growth=4.)


def network(count,link,rng,noise):
    wake.COUNT,wake.LINK = count,link
    xi,inside,between,unit = wake.build(rng)
    n = UNITS*count
    W,gain = inside+between,np.ones(n,np.float32)
    del inside,between
    def step(x,a,z):
        h = gain*(x@W.T)-wake.FATIGUE*a+wake.LEVEL*z+1e-9
        y = np.where(h>=0,1.,-1.).astype(np.float32)
        return y,a+(y-a)/wake.TAU
    x,a = noise.choice((-1.,1.),size=(wake.TUNERS,n)).astype(np.float32),np.zeros((wake.TUNERS,n),np.float32)
    for t in range(wake.TUNE):
        y,a = step(x,a,noise.standard_normal((wake.TUNERS,n),dtype=np.float32))
        gain = np.clip(gain*np.exp(wake.RATE*np.sign((y!=x).mean(axis=0)-wake.TARGET)),.01,100.).astype(np.float32)
        x = y
    def held(x):
        o = np.einsum("tmu,mpu->tmp",x.reshape(TRIALS,count,UNITS),xi)/UNITS
        return np.abs(o).argmax(axis=2),np.abs(o).max(axis=2)>wake.NEAR
    xa,aa = noise.choice((-1.,1.),size=(TRIALS,n)).astype(np.float32),np.zeros((TRIALS,n),np.float32)
    for t in range(BURN):
        xa,aa = step(xa,aa,noise.standard_normal((TRIALS,n),dtype=np.float32))
    xb,ab,xc,ac = xa.copy(),aa.copy(),xa.copy(),aa.copy()
    rows = np.arange(TRIALS)
    xb[rows,noise.integers(UNITS,size=TRIALS)] *= -1   # one reversed unit in module 0; otherwise the same noise as A
    first,ok = held(xa)
    last = np.where(ok,first,-1)
    start = last.copy()
    changes = np.zeros((WINDOW//BIN,TRIALS))
    reach,free,kept,near = {},{},{},0.
    for t in range(WINDOW):
        za = noise.standard_normal((TRIALS,n),dtype=np.float32)
        xa,aa = step(xa,aa,za)
        xb,ab = step(xb,ab,za)
        xc,ac = step(xc,ac,noise.standard_normal((TRIALS,n),dtype=np.float32))   # unrelated noise
        ia,na = held(xa)
        near += float(na.mean())/WINDOW
        moved = na&(ia!=last)&(last>=0)
        changes[t//BIN] += moved.sum(axis=1)
        last = np.where(na,ia,last)
        if t in LAGS:
            ib,nb = held(xb)
            ic,nc = held(xc)
            reach[t] = float((na&nb&(ia!=ib)).sum(axis=1).mean())
            free[t] = float((na&nc&(ia!=ic)).sum(axis=1).mean())
            kept[t] = float((na&(start>=0)&(ia==start)).sum(axis=1).mean()/max((start>=0).sum(axis=1).mean(),1e-6))
    per = changes.mean()
    return dict(reach=[reach[t] for t in LAGS],unrelated=[free[t] for t in LAGS],share_still_held=[kept[t] for t in LAGS],
                time_near_a_pattern=near,changes_per_module_per_step=float(per/BIN/count),
                variance_over_mean_of_changes=float(changes.var()/max(per,1e-9)),
                share_of_bins_with_a_quarter_changing=float((changes>count/4).mean()),mean_gain=float(gain.mean()))


def run(part):
    seed,case = part.split(":")
    count,link = CASES[case]
    nets = [network(count,link,np.random.default_rng([20271000+int(seed),i,count]),np.random.default_rng([20271000+int(seed),i,sum(map(ord,part))]))
            for i in range(2 if count<64 else 1)]
    return {k:np.mean([x[k] for x in nets],axis=0).tolist() for k in nets[0]}


def half(values,rising):
    """First listed lag at which a series has covered half of its way; None if it never does."""
    v = np.array(values)
    hit = v>=v[-1]/2 if rising else v<=(1+v[-1])/2
    return int(LAGS[int(np.argmax(hit))]) if hit.any() else None


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    out = {}
    for case,(count,link) in CASES.items():
        mine = [r for p,r in rows.items() if p.split(":")[1]==case]
        z = {k:np.mean([r[k] for r in mine],axis=0).tolist() for k in mine[0]}
        z.update(modules=count,link=link,lag_to_half_unrelated=half(z["unrelated"],True),lag_to_half_replaced=half(z["share_still_held"],False),
                 reach_per_network=[r["reach"][-1] for r in mine])
        out[case] = z
    counts = ("count_8","count_16","count_32","count_64")
    life = [out[c]["lag_to_half_replaced"] for c in counts]
    checks = dict(lifetime=life,bunching={c:out[c]["variance_over_mean_of_changes"] for c in out},
                  reach_growth=out["count_64"]["reach"][-1]/max(out["count_8"]["reach"][-1],1e-6))
    checks["forecast_met"] = dict(tempo=None not in life and max(life)/min(life)<=FORECAST["lifetime_factor"],
                                  bunched=all(checks["bunching"][c]>FORECAST["bunched"] for c in counts) and checks["bunching"]["link_0"]<FORECAST["unbunched"],
                                  reach=checks["reach_growth"]>=FORECAST["reach_growth"])
    return dict(sources=SOURCES,inputs=ids,lags=list(LAGS),result=out,checks=checks,forecast=FORECAST,
                scope="Linked self-tuned modules of 256 units and eight patterns, noise 1. Reach: modules in which the held pattern "
                      "differs after one unit in module 0 is reversed, under identical noise. Unrelated: the same under unrelated "
                      "noise. Share still held: modules holding the pattern they held at the start. Changes are counted in bins of "
                      "16 steps; variance over mean of the changes per bin is near or below 1 when modules change independently. "
                      "Three seeds of two networks, one network at 64 modules.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
