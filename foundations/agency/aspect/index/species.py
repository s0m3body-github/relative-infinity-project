"""A map of the loop index over four anatomical axes, for placing species by their published wiring."""
import json
from math import pi,sqrt
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
NAME = "agency-index-species-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"species.py":sha(HERE/"species.py")}
SIZE,MODULES,K,GAIN = 64,8,8,1.
SENSE,DRIVE,STRENGTH = .5,.5,.5
BURN,WINDOW,TRIALS,NETWORKS = 128,512,600,3
SEED,SHORT,LATE = 20270107,4,64
UNIT = "1:1:24"


def network(recurrent,release,delay,world,rng,noise):
    """Layered modules. Each input comes from any module with probability `recurrent`, otherwise from the layer before.
    Every unit's output reaches its targets on a step with probability `release`. The last layer returns to the first
    through the outside after `delay` steps."""
    n = SIZE*MODULES
    W = np.zeros((n,n))
    for i in range(n):
        home = i//SIZE
        for _ in range(K):
            if rng.random()<recurrent:
                m = rng.integers(MODULES)
            elif home:
                m = home-1
            else:
                continue
            W[i,m*SIZE+rng.integers(SIZE)] += rng.normal()*GAIN/sqrt(K*release)
    A = rng.normal(size=(SIZE,SIZE))
    bias = 1.e-6*rng.normal(size=n)
    phase = noise.uniform(0,2*pi,size=(TRIALS,1))
    target = np.zeros(n)
    target[:SIZE] = DRIVE
    def step(x,buf,z,sent,t):
        h = (x*sent)@W.T+bias+STRENGTH*z+target*np.sin(2*pi*t/32+phase)
        h[:,:SIZE] += world*SENSE*buf[t%delay]
        x = np.where(h>=0,1.,-1.)
        buf[t%delay] = x[:,-SIZE:]@A.T/sqrt(SIZE)
        return x
    draw = lambda:(noise.normal(size=(TRIALS,n)),noise.random((TRIALS,n))<release)
    a,buf = noise.choice((-1.,1.),size=(TRIALS,n)),np.zeros((delay,TRIALS,SIZE))
    for t in range(BURN):
        a = step(a,buf,*draw(),t)
    b,bufb = a.copy(),buf.copy()
    rows,site = np.arange(TRIALS),noise.integers(n,size=TRIALS)
    used,duration,count,won = 0.,np.zeros(TRIALS),np.zeros(TRIALS),np.zeros(TRIALS,bool)
    for t in range(WINDOW):
        za,sent = draw()
        zb = za.copy()
        if t==0:
            zb[rows,site] *= -1
        a,b = step(a,buf,za,sent,BURN+t),step(b,bufb,zb,sent,BURN+t)
        back = (a!=b)[rows,site]
        if t==0:
            used = float(back.mean())
        if t>SHORT:
            duration += t*back
            count += back
        if t>LATE:
            won |= back
    return dict(used=used,duration=float(duration.mean()),returns=float(count.mean()),won=float(won.mean()),
                mean_return_time=float(duration.sum()/count.sum()) if count.sum() else 0.)


def run(part):
    recurrent,release,delay,world = part.split(":")
    nets = [network(float(recurrent),float(release),int(delay),int(world),np.random.default_rng([SEED,i]),
                    np.random.default_rng([SEED,i,sum(map(ord,part))])) for i in range(NETWORKS)]
    return {k:float(np.mean([x[k] for x in nets])) for k in nets[0]}


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    unit = rows[UNIT+":1"]
    table = {}
    for p,z in sorted(rows.items()):
        key,world = p.rsplit(":",1)
        table.setdefault(key,{})["with_outside_loop" if world=="1" else "internal_only"] = dict(
            index=z["duration"]/unit["duration"],returns=z["returns"]/unit["returns"],won=z["won"],used=z["used"],
            mean_return_time=z["mean_return_time"])
    return dict(sources=SOURCES,inputs=ids,unit="fully recurrent, reliable release, outside delay 24, with outside loop",
                axes=dict(key="recurrent share : release probability : outside delay in steps"),map=table,raw=rows,
                scope="A lookup map for placing species once their recurrent share, release probability and sensorimotor delay are "
                      "transcribed. 512 threshold units in 8 layers at gain 1. Unreliable release adds open outcomes that are shared "
                      "between the paired copies and never flipped. Size is left out because the index did not depend on it. "
                      "The index definition carries the open challenges recorded in the protocol.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
