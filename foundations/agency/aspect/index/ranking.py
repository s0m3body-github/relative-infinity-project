"""Which reading of one network orders the known states best?"""
import json
from math import log2,pi,sqrt
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
NAME = "agency-index-ranking-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"ranking.py":sha(HERE/"ranking.py")}
MODULES,SIZE,K,BETWEEN = 8,64,8,.25
CORE = MODULES*SIZE
MEM,ETA,MEMORY,SENSE,DELAY = 64,1/64,.5,.5,24
BURN,WINDOW,TRIALS,NETWORKS = 128,512,800,3
STRENGTH,DRIVE,SEED,SHORT,LATE = .5,.5,20270104,4,64
PULSE,PROBE,PROBED = 32,64,40
SENSORY,MOTOR,PROBE_AT = 0,6,2
# Even modules are one hemisphere, odd modules the other. Sensory input, motor output and the pulse sit in the even one.
# Fields: world path, memory write, factor on every coupling, factor on the motor module's input, common drive,
# noise on, hemisphere removed, callosal links cut, self-loops only.
STATES = {"awake":(1,1,1.,1.,0.,1,0,0,0),"paralysed":(0,1,1.,1.,0.,1,0,0,0),"amnesia":(1,0,1.,1.,0.,1,0,0,0),
          "one_hemisphere":(1,1,1.,1.,0.,1,1,0,0),"callosal_cut":(1,1,1.,1.,0.,1,0,1,0),
          "lucid_dream":(0,1,1.,1.,0.,1,0,0,0),"dream":(0,0,1.,.25,0.,1,0,0,0),
          "sedated":(1,1,.5,1.,0.,1,0,0,0),"deep":(1,1,.25,1.,0.,1,0,0,0),"seizure":(1,1,1.,1.,3.,1,0,0,0),
          "noiseless":(1,1,1.,1.,0.,0,0,0,0),"self_loops":(0,0,1.,1.,0.,1,0,0,1)}
# Ordered tiers from the fit-3 anchors and the clinical readings. Equal tiers are ties. Reports can be wrong.
TIERS = {"awake":4,"paralysed":4,"amnesia":4,"one_hemisphere":4,"callosal_cut":4,"lucid_dream":3,"dream":3,
         "sedated":2,"deep":1,"seizure":1,"noiseless":0,"self_loops":0}
READINGS = ("duration","late_returns","won","first_return_beyond_short","evoked_complexity","evoked_late_extent")


def build(gain,only_self,rng):
    W,cross = np.zeros((CORE,CORE)),np.zeros((CORE,CORE),bool)
    if only_self:
        W[np.arange(CORE),np.arange(CORE)] = rng.normal(size=CORE)*gain
        return W,cross
    for i in range(CORE):
        home = i//SIZE
        for _ in range(K):
            m = (home+rng.integers(1,MODULES))%MODULES if rng.random()<BETWEEN else home
            j = m*SIZE+rng.integers(SIZE)
            W[i,j] += rng.normal()*gain/sqrt(K)
            cross[i,j] = (m-home)%2==1
    return W,cross


def phrases(bits):
    seen,word,count = set(),b"",0
    for i in range(len(bits)):
        word += bits[i:i+1]
        if word not in seen:
            seen.add(word)
            count += 1
            word = b""
    return count


def network(state,gain,rng,noise):
    world,write,factor,frontal,seizure,noisy,half,cut,only_self = STATES[state]
    W,cross = build(gain,only_self,rng)
    A,P,Q = rng.normal(size=(SIZE,SIZE)),rng.normal(size=(MEM,CORE)),rng.normal(size=(CORE,MEM))
    alive = np.ones(CORE)
    if half:
        alive[(np.arange(CORE)//SIZE)%2==1] = 0
    if cut:
        W[cross] = 0
    W = W*alive[:,None]*alive[None,:]
    memory = 0. if only_self else MEMORY
    bias = 1.e-6*rng.normal(size=CORE)
    phase = noise.uniform(0,2*pi,size=(TRIALS,1))
    target = np.zeros(CORE)
    target[SENSORY*SIZE:(SENSORY+1)*SIZE] = DRIVE
    if seizure:
        target[:] = seizure
    sense,motor = slice(SENSORY*SIZE,(SENSORY+1)*SIZE),slice(MOTOR*SIZE,(MOTOR+1)*SIZE)
    def step(x,m,buf,z,t):
        h = factor*(x@W.T)+factor*memory*(m@Q.T)/sqrt(MEM)
        h[:,motor] *= frontal
        h += bias+noisy*STRENGTH*z+target*np.sin(2*pi*t/32+phase)
        h[:,sense] += factor*world*SENSE*buf[t%DELAY]
        x = alive*np.where(h>=0,1.,-1.)
        buf[t%DELAY] = x[:,motor]@A.T/sqrt(SIZE)
        return x,(1-ETA)*m+ETA*write*np.tanh(x@P.T/sqrt(CORE))
    a,m,buf = alive*noise.choice((-1.,1.),size=(TRIALS,CORE)),np.zeros((TRIALS,MEM)),np.zeros((DELAY,TRIALS,SIZE))
    for t in range(BURN):
        a,m = step(a,m,buf,noise.normal(size=(TRIALS,CORE)),t)
    b,mb,bufb = a.copy(),m.copy(),buf.copy()
    rows = np.arange(TRIALS)
    site = noise.choice(np.flatnonzero(alive),TRIALS)
    late,duration,first = np.zeros(TRIALS),np.zeros(TRIALS),np.zeros(TRIALS,int)
    for t in range(WINDOW):
        za = noise.normal(size=(TRIALS,CORE))
        zb = za.copy()
        if t==0:
            zb[rows,site] *= -1
        a,m = step(a,m,buf,za,BURN+t)
        b,mb = step(b,mb,bufb,zb,BURN+t)
        back = (a!=b)[rows,site]
        if t==0:
            used = float(back.mean())
        else:
            first[back&(first==0)] = t
        if t>SHORT:
            duration += t*back
        if t>LATE:
            late += back
    out = dict(units=float(alive.sum()),used=used,duration=float(duration.mean()),late_returns=float(late.mean()),
               won=float((late>0).mean()),first_return_beyond_short=float(np.maximum(0,first-SHORT).mean()))
    b,mb,bufb = a.copy(),m.copy(),buf.copy()
    b[:,PROBE_AT*SIZE:PROBE_AT*SIZE+PULSE] *= -1
    frames = []
    for t in range(PROBE):
        z = noise.normal(size=(TRIALS,CORE))
        a,m = step(a,m,buf,z,BURN+WINDOW+t)
        b,mb = step(b,mb,bufb,z,BURN+WINDOW+t)
        frames.append((a!=b)[:PROBED])
    frames = np.array(frames).transpose(1,0,2)
    out.update(evoked_complexity=float(np.mean([phrases(f.astype(np.uint8).tobytes())*log2(f.size)/f.size for f in frames])),
               evoked_late_extent=float(np.mean([f[-16:].any(axis=0).mean() for f in frames])))
    return out


def run(part):
    state,gain = part.split(":")
    nets = [network(state,float(gain),np.random.default_rng([SEED,i]),
                    np.random.default_rng([SEED,i,sum(map(ord,part))])) for i in range(NETWORKS)]
    z = {k:float(np.mean([x[k] for x in nets])) for k in nets[0]}
    z["duration_scatter"] = float(np.std([x["duration"] for x in nets]))
    return z


def tau(x,y):
    """Kendall's tau-b with ties."""
    c = d = tx = ty = 0
    for i in range(len(x)):
        for j in range(i):
            a,b = np.sign(x[i]-x[j]),np.sign(y[i]-y[j])
            if a==0 and b==0:
                continue
            if a==0:
                tx += 1
            elif b==0:
                ty += 1
            elif a==b:
                c += 1
            else:
                d += 1
    n = sqrt((c+d+tx)*(c+d+ty))
    return (c-d)/n if n else None


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    names = list(STATES)
    tiers = [TIERS[s] for s in names]
    out,summary = {},{r:[] for r in READINGS}
    for gain in sorted({p.split(":")[1] for p in rows},key=float):
        unit = rows[f"awake:{gain}"]
        out[gain] = {}
        for r in READINGS:
            v = [rows[f"{s}:{gain}"][r]/unit[r] if unit[r] else 0. for s in names]
            # Values within 5% of waking count as tied, so that scatter does not decide the order.
            w = [round(x/.05)*.05 for x in v]
            wrong = [f"{names[i]} {v[i]:.3g} against {names[j]} {v[j]:.3g}" for i in range(len(names)) for j in range(len(names))
                     if tiers[i]>tiers[j] and w[i]<w[j]]
            t = tau(tiers,w)
            out[gain][r] = dict(values=dict(zip(names,v)),tau=t,reversed_pairs=wrong)
            summary[r].append(t)
    return dict(sources=SOURCES,inputs=ids,fit="fit-3, scored by order",tiers=TIERS,by_core_gain=out,
                mean_tau={r:float(np.mean([x for x in v if x is not None])) for r,v in summary.items()},
                worst_tau={r:float(min(x for x in v if x is not None)) for r,v in summary.items()},
                raw=rows,
                scope="One toy network. Twelve states in five ordered tiers taken from the fit-3 anchors and clinical readings. "
                      "The tiers rest partly on subjective reports. The score is rank agreement, not a fit to values. "
                      "lucid_dream and paralysed are the same toy state and sit in different tiers, so no reading can reach 1.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
    else:
        evidence("summary",score())
    verdict("diagnostic")
