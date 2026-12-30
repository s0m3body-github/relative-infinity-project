"""How the loop index changes with the size of a network and with semi-autonomous arms."""
import json
from math import log,pi,sqrt
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
NAME = "agency-index-scale-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"scale.py":sha(HERE/"scale.py")}
SIZE,K,BETWEEN,GAIN = 64,8,.25,.6
MEM,ETA,MEMORY,SENSE,DELAY = 64,1/64,.5,.5,24
BURN,WINDOW,TRIALS,NETWORKS = 128,512,600,3
STRENGTH,DRIVE,SEED,SHORT,LATE = .5,.5,20270103,4,64
CENTRE,ARMS = 4,8


def build(modules,arms,link,rng):
    """The first modules-arms modules form the centre. Arms follow and link to the centre with weight link."""
    n,centre = modules*SIZE,modules-arms
    W = np.zeros((n,n))
    for i in range(n):
        home = i//SIZE
        for _ in range(K):
            w,m = 1.,home
            if rng.random()<BETWEEN and modules>1:
                if home<centre:
                    if arms and rng.random()<.5:
                        w,m = link,centre+rng.integers(arms)
                    elif centre>1:
                        m = (home+rng.integers(1,centre))%centre
                elif rng.random()<.5:
                    w,m = link,rng.integers(centre)
                else:
                    m = centre+(home-centre+rng.choice((-1,1)))%arms
            W[i,m*SIZE+rng.integers(SIZE)] += w*rng.normal()*GAIN/sqrt(K)
    return W


def network(modules,arms,link,factor,rng,noise):
    n,centre = modules*SIZE,(modules-arms)*SIZE
    W = build(modules,arms,link,rng)
    A,P,Q = rng.normal(size=(SIZE,SIZE)),rng.normal(size=(MEM,centre)),rng.normal(size=(centre,MEM))
    bias = 1.e-6*rng.normal(size=n)
    phase = noise.uniform(0,2*pi,size=(TRIALS,1))
    target = np.zeros(n)
    target[:SIZE] = DRIVE
    def step(x,m,buf,z,t):
        h = factor*(x@W.T)
        h[:,:centre] += factor*MEMORY*(m@Q.T)/sqrt(MEM)
        h += bias+STRENGTH*z+target*np.sin(2*pi*t/32+phase)
        h[:,:SIZE] += factor*SENSE*buf[t%DELAY]
        x = np.where(h>=0,1.,-1.)
        buf[t%DELAY] = x[:,-SIZE:]@A.T/sqrt(SIZE)
        return x,(1-ETA)*m+ETA*np.tanh(x[:,:centre]@P.T/sqrt(centre))
    a,m,buf = noise.choice((-1.,1.),size=(TRIALS,n)),np.zeros((TRIALS,MEM)),np.zeros((DELAY,TRIALS,SIZE))
    for t in range(BURN):
        a,m = step(a,m,buf,noise.normal(size=(TRIALS,n)),t)
    b,mb,bufb = a.copy(),m.copy(),buf.copy()
    rows = np.arange(TRIALS)
    site = noise.integers(n,size=TRIALS)
    late,duration = np.zeros(TRIALS),np.zeros(TRIALS)
    reached = np.zeros(TRIALS,bool)
    for t in range(WINDOW):
        za = noise.normal(size=(TRIALS,n))
        zb = za.copy()
        if t==0:
            zb[rows,site] *= -1
        a,m = step(a,m,buf,za,BURN+t)
        b,mb = step(b,mb,bufb,zb,BURN+t)
        differ = a!=b
        back = differ[rows,site]
        reached |= differ[:,:centre].any(axis=1)
        if t>SHORT:
            duration += t*back
        if t>LATE:
            late += back
    inner = site<centre
    out = dict(units=n,duration=float(duration.mean()),won=float((late>0).mean()),
               duration_centre_sites=float(duration[inner].mean()),won_centre_sites=float((late[inner]>0).mean()))
    if arms:
        out.update(duration_arm_sites=float(duration[~inner].mean()),won_arm_sites=float((late[~inner]>0).mean()),
                   arm_outcomes_reaching_centre=float(reached[~inner].mean()))
    return out


def run(part):
    kind,a,b = part.split(":")
    modules,arms,link,factor = (int(a),0,1.,float(b)) if kind=="size" else (CENTRE+ARMS,ARMS,float(a),float(b))
    nets = [network(modules,arms,link,factor,np.random.default_rng([SEED,i]),
                    np.random.default_rng([SEED,i,sum(map(ord,part))])) for i in range(NETWORKS)]
    z = {k:float(np.mean([x[k] for x in nets])) for k in nets[0]}
    z["duration_scatter"] = float(np.std([x["duration"] for x in nets]))
    return z


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    unit = rows["size:8:1"]
    size = {}
    for p,z in rows.items():
        kind,a,b = p.split(":")
        if kind=="size":
            size.setdefault(b,{})[a] = dict(units=z["units"],per_outcome=z["duration"]/unit["duration"],won=z["won"],
                                            summed=z["duration"]*z["units"]/(unit["duration"]*unit["units"]))
    full = sorted(size["1"].items(),key=lambda kv:int(kv[0]))
    x = [log(v["units"]) for _,v in full if v["per_outcome"]>0]
    slope = lambda key:float(np.polyfit(x,[log(v[key]) for _,v in full if v["per_outcome"]>0],1)[0]) if len(x)>2 else None
    arms = {}
    for p,z in rows.items():
        kind,a,b = p.split(":")
        if kind=="arms":
            arms.setdefault(b,{})[a] = dict(per_outcome=z["duration"]/unit["duration"],
                                            centre_sites=z["duration_centre_sites"]/unit["duration"],
                                            arm_sites=z["duration_arm_sites"]/unit["duration"],
                                            won_centre_sites=z["won_centre_sites"],won_arm_sites=z["won_arm_sites"],
                                            arm_outcomes_reaching_centre=z["arm_outcomes_reaching_centre"],
                                            summed=z["duration"]*z["units"]/(unit["duration"]*unit["units"]))
    return dict(sources=SOURCES,inputs=ids,unit="eight modules of 64 units, awake",fit="exploratory, outside fit-2",
                size=size,exponent_per_outcome=slope("per_outcome"),exponent_summed=slope("summed"),arms=arms,raw=rows,
                scope="Toy networks at fixed inputs per unit, fixed share of links between modules, one store and one world path. "
                      "The arm layout puts two thirds of the units in eight arm modules that link to a four-module centre. "
                      "Only the centre reads and writes the store. No species anatomy is modelled.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
