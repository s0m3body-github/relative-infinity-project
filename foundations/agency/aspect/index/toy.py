"""Which forms of a loop-indeterminacy index can meet the fixed anchors? Threshold networks."""
import json
from math import sqrt
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
NAME = "agency-index-toy-run"
RECIPE = HERE.parents[3]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {"toy.py":sha(HERE/"toy.py")}
N,K,LAYER,BLOCK = 256,8,32,16
BURN,WINDOW,LATE,TRIALS,NETWORKS = 64,64,16,400,6
STRENGTH,SEED,TOLERANCE = .5,20261230,1.e-3
CANDIDATES = ("source","source_efficacy","source_return","source_return_lasting")


def build(topology,gain,rng):
    W = np.zeros((N,N))
    for i in range(N):
        if topology=="recurrent":
            cols = rng.choice(N,K,replace=False)
        elif topology=="forward" and i>=LAYER:
            cols = (i//LAYER-1)*LAYER+rng.choice(LAYER,K,replace=False)
        else:
            continue
        W[i,cols] = rng.normal(size=K)
    return W*gain/sqrt(K),1.e-3*rng.normal(size=N)


def step(x,W,bias,noise,s):
    return np.where(x@W.T+bias+s*noise>=0,1.,-1.)


def coarse(history):
    return np.mean(history,axis=0).reshape(TRIALS,N//BLOCK,BLOCK).mean(axis=2)


def network(topology,gain,s,rng):
    W,bias = build(topology,gain,rng)
    def bits():
        return rng.choice((-1.,1.),size=(TRIALS,N))
    a,d = bits(),bits()
    for _ in range(BURN):
        a,d = step(a,W,bias,bits(),s),step(d,W,bias,bits(),s)
    b,c = a.copy(),a.copy()
    rows = np.arange(TRIALS)
    site = rng.integers(N,size=TRIALS)
    damage,back = np.zeros(WINDOW),np.zeros(TRIALS,bool)
    late = {k:[] for k in "abcd"}
    for t in range(WINDOW):
        na = bits()
        nb = na.copy()
        if t==0:
            nb[rows,site] *= -1
        a,b,c,d = step(a,W,bias,na,s),step(b,W,bias,nb,s),step(c,W,bias,bits(),s),step(d,W,bias,bits(),s)
        differ = a!=b
        if t==0:
            used = differ[rows,site].mean()
        else:
            damage[t] = differ.sum(axis=1).mean()/N
            back |= differ[rows,site]
        if t>=WINDOW-LATE:
            for k,v in zip("abcd",(a,b,c,d)):
                late[k].append(v)
    A,B,C,D = (coarse(late[k]) for k in "abcd")
    def gap(x,y):
        return float(abs(x-y).mean())
    return dict(used=float(used),spread=float(damage[1:].mean()),back=float(back.mean()),
                flip=gap(A,B),other_noise=gap(A,C),unrelated=gap(A,D),
                activity=float(a.mean()),record=float(abs(a).mean()))


def run(part):
    topology,gain,source = part.split("-")
    s = 0. if source=="none" else STRENGTH
    rng = np.random.default_rng([SEED,sum(map(ord,part))])
    nets = [network(topology,float(gain),s,rng) for _ in range(NETWORKS)]
    z = {k:float(np.mean([n[k] for n in nets])) for k in nets[0]}
    z["scatter"] = {k:float(np.std([n[k] for n in nets])) for k in nets[0]}
    lasting = min(1.,z["flip"]/z["unrelated"]) if z["unrelated"]>0 else 0.
    z["lasting"] = lasting
    z["swamping"] = z["flip"]/z["other_noise"] if z["other_noise"]>0 else None
    u = z["used"] if s else 0.
    z["candidates"] = dict(source=u,source_efficacy=u*z["spread"],source_return=u*z["back"],
                           source_return_lasting=u*z["back"]*lasting)
    return z


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    rows = {p:r["row"] for (p,),r in data.items()}
    loops = [p for p in rows if p.startswith("recurrent") and p.endswith("open")]
    table,verdicts = {},{}
    for name in CANDIDATES:
        # Toy stand-in for the unit anchor: the noisy recurrent network where this candidate is largest.
        ref = max(loops,key=lambda p:rows[p]["candidates"][name])
        unit = rows[ref]["candidates"][name]
        table[name] = dict(reference=ref,unit=unit,
                           values={p:(z["candidates"][name]/unit if unit else None) for p,z in rows.items()})
        v = table[name]["values"]
        vacuum,cpu,forward = v["empty-0-open"],v["recurrent-2-none"],max(v[p] for p in v if p.startswith("forward") and p.endswith("open"))
        verdicts[name] = dict(vacuum_with_fluctuations=vacuum,deterministic_loop=cpu,forward_only=forward,
                              meets_vacuum=vacuum<=TOLERANCE,meets_processor=cpu<=TOLERANCE,
                              separates_forward=forward<=TOLERANCE,
                              gain_sweep={p.split("-")[1]:v[p] for p in loops})
    return dict(sources=SOURCES,inputs=ids,tolerance=TOLERANCE,candidates=table,anchors=verdicts,
                raw={p:{k:z[k] for k in ("used","spread","back","lasting","swamping","flip","other_noise","unrelated")}
                     for p,z in rows.items()},
                stored_tape="A stored tape gives the same trajectories as the open rows and scores zero by definition.",
                scope="Toy networks only. The unit here is a stand-in and no estimate for a human brain.")


if __name__=="__main__":
    if len(sys.argv)>1:
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=run(sys.argv[1])))
        verdict("diagnostic")
    else:
        z = score()
        evidence("summary",z)
        verdict("diagnostic")
