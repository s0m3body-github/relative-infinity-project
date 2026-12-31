"""Can a reversed open outcome decide which stored content a network holds later? Fatigue makes each content temporary."""
import json
from math import log2,pi,sqrt
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
NAME = "agency-index-steer-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"steer.py":sha(HERE/"steer.py")}
N,K,STORED,CUE,TAU = 512,8,8,320,16
BURN,WINDOW,TRIALS,NETWORKS,SEED,LATE = 256,1024,300,3,20270113,64
LAGS,NEAR = (32,128,511,1023),.5
# coupling factor, noise kept, common drive
STATES = {"awake":(1.,1,0.),"sedated":(.5,1,0.),"deep":(.25,1,0.),"seizure":(1.,1,3.),"noiseless":(1.,0,0.)}
TIERS = {"awake":3,"sedated":2,"deep":1,"seizure":1,"noiseless":0}
READINGS = ("late_return_count","index_decided","kept_bits","switches","returns_times_kept")


def network(state,fatigue,share,level,rng,noise):
    factor,keep,drive = STATES[state]
    level *= keep
    xi = rng.choice((-1.,1.),size=(STORED,N))
    H = xi.T@xi/N
    np.fill_diagonal(H,0)
    R = np.zeros((N,N))
    for i in range(N):
        R[i,rng.choice(N,K,replace=False)] = rng.normal(size=K)/sqrt(K)
    W = share*H*sqrt(N/STORED)+(1-share)*R
    def step(x,a,z,t):
        h = factor*(x@W.T-fatigue*a)+level*z+drive*np.sin(2*pi*t/8)+1e-9
        x = np.where(h>=0,1.,-1.)
        return x,a+(x-a)/TAU
    def settle(trials):
        x = noise.choice((-1.,1.),size=(trials,N))
        a = np.zeros((trials,N))
        for t in range(BURN):
            x,a = step(x,a,noise.normal(size=(trials,N)),t)
        return x,a
    held = lambda x:((np.abs(x@xi.T)/N).argmax(axis=1),(np.abs(x@xi.T)/N).max(axis=1)>NEAR,np.sign((x@xi.T)[np.arange(len(x)),(np.abs(x@xi.T)).argmax(axis=1)]))
    bits = lambda acc:log2(STORED)*max(0.,(acc-1/STORED)/(1-1/STORED))
    xa,aa = settle(TRIALS)
    xb,ab,rows,site = xa.copy(),aa.copy(),np.arange(TRIALS),noise.integers(N,size=TRIALS)
    count,index,sign,apart = np.zeros(TRIALS),{},{},{}
    for t in range(WINDOW):
        za = noise.normal(size=(TRIALS,N))
        zb = za.copy()
        if t==0:
            zb[rows,site] *= -1
        (xa,aa),(xb,ab) = step(xa,aa,za,BURN+t),step(xb,ab,zb,BURN+t)
        if t>LATE:
            count += (xa!=xb)[rows,site]
        if t in LAGS:
            (ia,na,sa),(ib,nb,sb) = held(xa),held(xb)
            index[t] = float((na&nb&(ia!=ib)).mean())
            sign[t] = float((na&nb&(ia==ib)&(sa!=sb)).mean())
            apart[t] = float((xa!=xb).mean())
    # A cued stored pattern, named later; and how often the content held changes in a free run.
    x,a = settle(TRIALS)
    label = noise.integers(STORED,size=TRIALS)
    x[:,:CUE] = xi[label,:CUE]
    kept,switches,dwell_in,last = {},np.zeros(TRIALS),np.zeros(TRIALS),held(x)[0]
    seen = np.zeros((TRIALS,STORED),bool)
    for t in range(1,WINDOW):
        x,a = step(x,a,noise.normal(size=(TRIALS,N)),BURN+t)
        i,near,_ = held(x)
        switches += near&(i!=last)
        last = np.where(near,i,last)
        dwell_in += near
        seen[rows[near],i[near]] = True
        if t in LAGS:
            kept[t] = bits(float(((np.abs(x@xi.T)).argmax(axis=1)==label).mean()))
    k = float(np.mean(list(kept.values())))
    return dict(late_return_count=float(count.mean()),index_decided=float(np.mean(list(index.values()))),index_decided_late=index[LAGS[-1]],
                sign_decided=float(np.mean(list(sign.values()))),apart_late=apart[LAGS[-1]],kept_bits=k,kept_at_32=kept[32],
                switches=float(switches.mean()),time_near_a_pattern=float(dwell_in.mean()/WINDOW),patterns_visited=float(seen.sum(axis=1).mean()),
                returns_times_kept=float(count.mean())*k,**{f"index_decided_at_{t}":v for t,v in index.items()})


def run(part):
    state,fatigue,share,level = part.split(":")
    nets = [network(state,float(fatigue),float(share),float(level),np.random.default_rng([SEED,i]),
                    np.random.default_rng([SEED,i,sum(map(ord,part))])) for i in range(NETWORKS)]
    return {k:float(np.mean([x[k] for x in nets])) for k in nets[0]}


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    points = sorted({p.split(":",1)[1] for p in rows})
    awake = {p:rows[f"awake:{p}"] for p in points}
    out = {}
    for p in points:
        rel = {s:{r:(rows[f"{s}:{p}"][r]/awake[p][r] if awake[p][r] else None) for r in READINGS} for s in STATES}
        ordered = {r:bool(awake[p][r]>0 and all(rel[s][r] is not None and rel[s][r]<.8 for s in STATES if s!="awake")
                          and rel["noiseless"][r]<.05) for r in READINGS}
        out[p] = dict(awake={k:awake[p][k] for k in ("late_return_count","index_decided","index_decided_late","sign_decided","kept_bits",
                                                     "kept_at_32","switches","time_near_a_pattern","patterns_visited","apart_late")},
                      relative_to_awake=rel,every_other_state_below_awake=ordered)
    top = sorted(points,key=lambda p:-awake[p]["index_decided"])[:8]
    return dict(sources=SOURCES,inputs=ids,key="fatigue : stored share : noise",by_point=out,largest_index_decided=top,
                points_ordered={r:[p for p in points if out[p]["every_other_state_below_awake"][r]] for r in READINGS},raw=rows,
                scope="512 threshold units, eight stored patterns mixed with random links, each unit fatigued by its own recent output "
                      "over 16 steps. Paired copies share all noise except one reversed sample. Index decided: both copies are near a "
                      "stored pattern and the patterns differ, averaged over lags 32 to 1,023. Sign decided is the same pattern with "
                      "opposite sign and is kept apart because fatigue alone alternates the sign.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
