"""Hold a released memory with no clock input to the decoder."""
import hashlib
import json
from itertools import product
from math import sqrt

import numpy as np

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .measure import D
from .decision import build, classify
from .memory_study import BLIND, calibrated
from .orbit import bounds, certified, encode

FILES=[*(D/f for f in ("__init__.py","memory.json","memory_study.py","measure.py","decision.py",
                        "hold-plan.md","hold-push.json","orbit.py","test_hold.py")),
       D.parent/"impact/assess.py","rip_queue/studies/present-hold.json",
       "rip_queue/recipes/present-hold-run.json","rip_queue/recipes/present-hold-score.json"]
PARTS=["tests","replay","reset",*[str(i) for i in range(64)],*[f"fine{i}" for i in range(12)]]


def delayed(x,differential):
    j=np.arange(1,9)
    z=x[::2]+1j*x[1::2]
    shift=(1+.001*(j/8 if differential else 1))*j*4096/4
    z=z*np.exp(-1j*shift)
    return np.rint(1e5*np.column_stack((z.real,z.imag)).ravel()).astype(np.int64)*100


def compare(x,banks,margin):
    ds=[bounds(x,b[:,:len(x)]) for b in banks]
    possible=[i for i in range(2) if certified(ds[i][1],ds[1-i][0],margin)]
    if len(possible)>1:
        raise ArithmeticError("inconsistent bounds")
    return dict(intervals=ds,answer=possible[0] if possible else -1)


def challenge(v,banks):
    x=encode(v)
    y=np.array(v,dtype=float)
    return dict(full=compare(x,banks,404),four=compare(x[:8],banks,286),
                common=compare(delayed(y,False),banks,0),
                drift=compare(delayed(y,True),banks,0))


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_hold")
    text=(D/"memory.json").read_text()
    state=json.loads(text)
    rows=state["results"]
    release=json.loads(text,parse_float=str)["results"]
    banks=[build(x,"all").astype(np.int64)*100 for x in calibrated(rows,"release")]
    data=dict(flags=[],records={},table=[hashlib.sha256(b.astype("<i8").tobytes()).hexdigest() for b in banks])
    if part=="replay":
        truth=np.tile(np.arange(2),len(BLIND))
        obs=np.array([rows[k]["states"][t]["release"] for k in BLIND for t in (0,1)])
        data["counts"]={}
        for method,d in product(("direct","both","moduli"),(0.,3.7)):
            code="release_all_"+method+("_wait" if d else "")
            z,_=classify([b/100 for b in banks],obs,method,d)
            old=state["audit"]["blind"][code]["decisions"]
            if z.tolist()!=[old[k][t][0] for k in BLIND for t in (0,1)]:
                data["flags"].append(code)
            data["counts"][code]=int(sum(z==truth))
        return data
    if part=="reset":
        keys=sorted(k for k in rows if k.endswith("_reset"))
    elif part.startswith("fine"):
        k=sorted(k for k in rows if k.startswith("64_"))[int(part[4:])]
        keys=[k,k.replace("64_","32_",1)]
    else:
        keys=BLIND[2*int(part):2*int(part)+2]
    for k in keys:
        samples=[s["release"] for s in release[k]["states"]]
        if part=="reset":
            if samples[0]!=samples[1]:
                data["flags"].append(k)
            data["records"][k]=[compare(encode(v),banks,404) for v in samples]
            if data["records"][k][0]!=data["records"][k][1]:
                data["flags"].append("different decisions")
        else:
            data["records"][k]=[challenge(v,banks) for v in samples]
    return data


def summarize(records):
    out={}
    for mode in ("full","four","common","drift"):
        hits=misses=unknown=0
        weakest=None
        for k,r in records.items():
            for age,s in enumerate(r):
                d=s[mode]
                if d["answer"]==age:
                    hits+=1
                elif d["answer"]<0:
                    unknown+=1
                else:
                    misses+=1
                a,b=d["intervals"][age][1],d["intervals"][1-age][0]
                margin=(sqrt(b)-sqrt(a))/100
                if weakest is None or margin<weakest[0]:
                    weakest=[margin,k,age]
        out[mode]=dict(correct=hits,wrong=misses,unresolved=unknown,weakest=weakest)
    return out


def review(rows):
    flags=[]
    if len({tuple(v["table"]) for k,v in rows.items() if k!="tests"})!=1:
        flags.append("different banks")
    blind={k:v for i in range(64) for k,v in rows[str(i)]["records"].items()}
    fine={k:v for i in range(12) for k,v in rows[f"fine{i}"]["records"].items()}
    if set(blind)!=set(BLIND) or len(fine)!=24 or len(rows["reset"]["records"])!=6:
        raise ValueError("coverage")
    score=summarize(blind)
    if score["full"]["correct"]<224:
        flags.append("hold")
    if score["drift"]["wrong"]<1:
        flags.append("mistuning forecast")
    for k,d in blind.items():
        for i,s in enumerate(d):
            if s["full"]["answer"]==i and s["common"]["answer"]==1-i:
                flags.append(["contradiction",k,i])
    return dict(flags=flags,tests=rows["tests"]["tests"],blind=score,
                replay=rows["replay"]["counts"],
                matched={n:summarize({k:v for k,v in fine.items() if k.startswith(n+"_")})
                         for n in ("32","64")})


if __name__=="__main__":
    run("present-hold",PARTS,FILES,evaluate,review)
