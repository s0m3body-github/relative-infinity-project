"""Test two opposite local work transfers sharing a fixed finite energy budget."""
import json
from itertools import product

import numpy as np

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .balance import split, classify, record
from .crossing import E0, Track, along, timed
from .releases import D, inputs, counts, matrix, original
from .return_study import trained
from .spectrum_study import FILES as ORIGINAL, GRID as EARLIER, fresh, observe
from .spectrum import TURN, Profile, design
from .temporary import Sections

GRID=[f"64_{l}_{a}" for l,a in product(range(1675,2156,32),(-68,-52,52,68))]
FINE=[f"128_{l}_{a}" for l,a in product((1707,2155),(-68,-52,52,68))]
PRIOR=[f"gain{i}_{g}" for i,g in product(range(8),(1,2,4))]
CHECK=["quiet","reset","mesh","matched"]
PARTS=["tests",*GRID,*FINE,*PRIOR,*CHECK]
FILES=[*ORIGINAL,*(D/f for f in ("spectrum_study.py","spectrum.json","balance.py","balance-plan.md",
                                 "balance-push.json","test_balance.py")),
       "rip_queue/studies/present-balance.json","rip_queue/recipes/present-balance-run.json",
       "rip_queue/recipes/present-balance-score.json"]


def passage(x,t,speed,flags,energy=E0/2,n=768):
    tau=TURN/speed
    low=along(x,t,tau,n,energy)
    a=along(x,t,tau,2*n,energy)
    b=timed(x,t,tau,2*n,energy)
    error=float(max(max(abs(low.work-a.work)),max(abs(a.work-b.work))))
    defect=float(max(max(abs(a.defect)),max(abs(b.defect))))
    if max(error,defect)>.01 or np.any(np.rint(a.work)!=np.rint(b.work)):
        flags.append("numerics")
    return a,b,[error,defect,float(min(a.minimum))]


def pair(a,b,flags):
    left,right=a[0],b[0]
    for separate in (False,True):
        if np.any(classify(record(left,right,separate))!=classify(record(a[1],b[1],separate))):
            flags.append("sign")
    value=left.work-right.work
    return dict(work=value.tolist(),score=counts(classify(record(left,right,False))),
                two=counts(classify(record(left,right,True))),
                time_difference=float(max(abs(left.time-right.time))))


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_balance")
    _,train,_=inputs("training")
    w=design(np.rint(train),np.tile([1.,-1.],len(train)//2))
    flags=[]
    out=dict(flags=flags)
    gain=.25
    if part in PRIOR:
        i,g=part[4:].split("_")
        gain=int(g)/8
        src=json.loads((D/"spectrum.json").read_text())["results"]
        keys=out["keys"]=EARLIER[int(i)*8:int(i)*8+8]
        x=np.array([s["release"] for k in keys for s in src[k]["flight"]])*1e5
    elif part in CHECK:
        out["keys"],x,_=inputs("reserved" if part=="matched" else part)
    else:
        f=out["flight"]=fresh(part)
        x=np.array([s["release"] for s in f])*1e5
        if max(max(s["drift"]) for s in f)>=.005:
            flags.append("flight")
        out["sections"]=observe(x,Sections(trained()),4.,256,E0,flags)
        out["fast"]=observe(x,Track("cubic",matrix("full")),1/16,96,E0,flags)
    out["linear"]=original(x,gain*w).tolist()
    plus=Profile(gain*w)
    minus=plus if part=="matched" else Profile(-gain*w)
    left,right=split(x,.5)
    results={}
    def track(name,z,t,rate=1.,energy=E0/2):
        u=passage(z,t,rate,flags,energy)
        results[name]=dict(work=u[0].work.tolist(),times=u[0].time.tolist(),limits=u[2])
        return u
    a=track("plus",left,plus)
    b=track("minus",right,minus)
    single=track("single",x,plus,energy=E0)
    out["balanced"]=pair(a,b,flags)
    out["scale"]=float(max(abs(2*a[0].work-single[0].work)))
    if out["scale"]>1.e-6:
        flags.append("scaling")
    if part=="matched" and np.any(record(a[0],b[0],False)):
        flags.append("identical arms")
    if part=="reset" and not np.array_equal(a[0].work[::2],a[0].work[1::2]):
        flags.append("reset")
    if part in GRID:
        for name,rate in (("slow",.99),("rapid",1.01)):
            p=track(name+"Plus",left,plus,rate)
            q=track(name+"Minus",right,minus,rate)
            out[name]=pair(p,q,flags)
            if name=="rapid":
                out["asynchronous"]=pair(a,q,flags)
        u,v=split(x,.51)
        out["unequal"]=pair(track("more",u,plus),track("less",v,minus),flags)
    out["arms"]=results
    return out


def scores(rows,keys,controls=False):
    first=[w for k in keys for w in rows[k]["arms"]["plus"]["work"]]
    second=[w for k in keys for w in rows[k]["arms"]["minus"]["work"]]
    a,b=np.array(first),np.array(second)
    values=dict(balanced=a-b,two=np.rint(a)-np.rint(b),
                single=[w for k in keys for w in rows[k]["arms"]["single"]["work"]],
                linear=[w for k in keys for w in rows[k]["linear"]])
    for name in (["fast","sections","rapid","slow","asynchronous","unequal"] if controls else []):
        values[name]=[w for k in keys for w in rows[k][name]["work"]]
    return {k:counts(classify(np.rint(v))) for k,v in values.items()}


def review(rows):
    flags=[]
    fresh=scores(rows,GRID,True)
    n=fresh["balanced"][0]
    if n<116 or n<=fresh["single"][0]:
        flags.append("balanced forecast")
    prior={}
    for g in (1,2,4):
        keys=[f"gain{i}_{g}" for i in range(8)]
        errors=[]
        for mode in ("single","balanced"):
            errors.append(float(max(abs(w-v) for k in keys for w,v in zip(
                (rows[k]["arms"] if mode=="single" else rows[k])[mode]["work"],
                rows[k]["linear"],strict=True))))
        prior[str(g)]=dict(scores=scores(rows,keys),errors=errors)
    for i,j in (("1","2"),("2","4")):
        x,y=prior[i]["errors"],prior[j]["errors"]
        if x[1]*y[0]>=x[0]*y[1]:
            flags.append("order")
    trials=GRID+FINE+PRIOR+CHECK
    limits=[v["limits"] for k in trials for v in rows[k]["arms"].values()]
    known=rows["mesh"]
    return dict(flags=flags,tests=rows["tests"]["tests"],fresh=fresh,prior=prior,
                fine=scores(rows,FINE),same=scores(rows,[p.replace("128_","64_",1) for p in FINE]),
                mesh=[known["balanced"]["work"][known["keys"].index(f"{n}_75")*2]
                      for n in (16,32,48,64,80,96,128)],
                scale=max(rows[k]["scale"] for k in trials),
                timing=max(rows[k]["balanced"]["time_difference"] for k in GRID),
                discrepancy=max(p[0] for p in limits),defect=max(p[1] for p in limits),
                minimum=min(p[2] for p in limits))


if __name__=="__main__":
    run("present-balance",PARTS,FILES,evaluate,review)
