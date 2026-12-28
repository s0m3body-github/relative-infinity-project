"""Unanimity, one bad port and common errors on physical clock histories."""
import json
from itertools import product
from pathlib import Path

import numpy as np

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ...releases import inputs
from ...spectrum_study import fresh
from ..internal import Contact, residual
from ..internal_study import GRID as EARLIER
from ..sweep_study import FILES as ORIGINAL, HERE as TRANSIT
from .trial import launch, profiles
from .gate import report
from .risk import score, bounds, single, threshold_frontier

HERE=Path(__file__).parent
FILES=[*ORIGINAL,TRANSIT/"sweep_study.py",TRANSIT/"sweep.json",
       TRANSIT.parent.parent/"decision.py",
       *(HERE/f for f in ("__init__.py","protocol.md","push.json","gate.py","risk.py",
                          "trial.py","test_gate.py")),
       "rip_queue/studies/present-veto.json","rip_queue/recipes/present-veto-run.json",
       "rip_queue/recipes/present-veto-score.json"]
GRID=[f"64_{l}_{a}" for l,a in product(range(1677,2158,32),(-72,-48,48,72))]
FINE=[k.replace("64_","128_",1) for k in GRID]
OLD=[f"old{i}" for i in range(16)]
CONTROL=["mesh","quiet","reset","ambiguous"]
PARTS=["tests","shape",*CONTROL,*OLD,*GRID,*FINE]
PAIRS={"duplicate":("full","copy",False),"opposed":("full","mirror",True),
       "wide":("early","late",True),"narrow":("narrow","other",True)}


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_gate")
    if part=="shape":
        bounds={}
        flags=[]
        for name,a in profiles().items():
            t=Contact(a)
            peak=t.bounds()["gradient"]
            error=residual(t,a)
            bounds[name]=[peak,error]
            if peak>=32 or error>1.e-9:
                flags.append(name)
        return dict(flags=flags,bounds=bounds)
    meta={}
    if part in OLD or part=="ambiguous":
        src=json.loads((TRANSIT/"internal.json").read_text())["results"]
        if part=="ambiguous":
            src.update(json.loads((TRANSIT/"sweep.json").read_text())["results"])
            keys=[f"{n}_{s}" for n in (64,96,128) for s in ("2073_-46","2137_46")]
        else:
            i=int(part[3:])
            keys=EARLIER[i*4:i*4+4]
        meta["keys"]=keys
        x=np.array([v["release"] for k in keys for v in src[k]["flight"]])*1.e5
    elif part in CONTROL:
        meta["keys"],x,_=inputs(part)
    else:
        f=meta["flight"]=fresh(part)
        x=np.array([s["release"] for s in f])*1.e5
    out=launch(x,stress=part in GRID,wait=part in OLD)
    out.update(meta)
    if "flight" in meta and max(max(z["drift"]) for z in f)>=.005:
        out["flags"].append("field")
    if part=="reset":
        for name,v in out["readings"]["centre"].items():
            if name!="entry" and v[::2]!=v[1::2]:
                out["flags"].append(["replacement",name])
    return out


def series(rows,keys,k,right=None):
    raw=[rows[p]["readings"][k] for p in keys]
    alt=[rows[p]["readings"][right or k] for p in keys]
    def marks(table,name):
        return [round(x) for r in table for x in r[name]]
    base="centre" if k=="unequal" else k
    first=[x for p in keys for x in rows[p]["readings"][base]["single"]]
    decisions={"single":[single(x) for x in first],"unit":[single(x,1.) for x in first]}
    words={"single":list(map(round,first))}
    for name,(u,v,opposed) in PAIRS.items():
        if k=="unequal" and name=="duplicate":
            continue
        a,b=marks(raw,u),marks(alt,v)
        words[name]=list(zip(a,b,strict=True))
        for pool in (False,True):
            decisions[name+("_pool" if pool else "")]=[report(j,l,opposed,pool) for j,l in words[name]]
    return decisions,words


def compare(rows,keys,k,right=None):
    y,w=series(rows,keys,k,right)
    scores={name:score(v) for name,v in y.items()}
    edge=threshold_frontier(w["single"])
    improves=[]
    # Strictly fewer blanks than any single threshold with no more errors.
    for name in w:
        if name=="single":
            continue
        _,blank,wrong,_=scores[name]
        if blank<min(b for e,b in edge if e<=wrong):
            improves.append(name)
    return dict(scores=scores,thresholds=edge,better=improves,
                lookup={name:bounds(v) for name,v in w.items()})


def review(rows):
    flags=[]
    groups={k:compare(rows,GRID,k) for k in rows[GRID[0]]["readings"]}
    for i in (-1,1):
        key=f"offset{i}"
        groups[f"opposite{i}"]=compare(rows,GRID,key,f"offset{-i}")
        groups[f"one{i}"]=compare(rows,GRID,key,"centre")
        s=groups[key]["scores"]
        if s["opposed_pool"][0]<116 or s["opposed_pool"][3]>=s["single"][3]:
            flags.append(["pooled offset",i])
        if s["opposed"][2]>=s["single"][2] or s["opposed"][1]<=s["single"][1]:
            flags.append(["agreement offset",i])
    fine=compare(rows,FINE,"centre")
    earlier={k:compare(rows,OLD,k) for k in ("centre","before","after")}
    for d in [*groups.values(),fine,*earlier.values()]:
        if not d["thresholds"] or any(not v for v in d["lookup"].values()):
            raise ValueError("unscored class")
    for parts in (GRID,FINE,OLD,CONTROL):
        decisions,_=series(rows,parts,"centre")
        if decisions["unit"]!=decisions["duplicate"]:
            flags.append("duplicate")
    y,_=series(rows,["mesh"],"centre")
    idx=[2*rows["mesh"]["keys"].index(f"{n}_75") for n in (16,32,48,64,80,96,128)]
    mesh={name:[v[i] for i in idx] for name,v in y.items()}
    if mesh["single"]!=[1]+[-1]*6:
        flags.append("original sign")
    if not any(mesh[k][1:].count(0)>=4 and earlier["centre"]["scores"][k][0]>=112
               for k in ("wide","narrow")):
        flags.append("timing forecast")
    a,_=series(rows,["ambiguous"],"centre")
    hard={k:v[1::2] for k,v in a.items()}
    if any(hard["single"]):
        flags.append("original ambiguity")
    readings=[v for v in rows.values() if "checks" in v]
    checks=[c for r in readings for c in r["checks"].values()]
    witness={}
    for parts,name in ((GRID,"coarse"),(FINE,"fine")):
        y,_=series(rows,parts,"centre")
        witness[name]={k:[[parts[i//2],i%2] for i,z in enumerate(v) if z and z!=(-1)**i]
                       for k,v in y.items()}
    return dict(flags=flags,tests=rows["tests"]["tests"],fresh=groups,fine=fine,old=earlier,
                mesh=mesh,ambiguous=hard,wrong=witness,
                controls={p:compare(rows,[p],"centre")["scores"] for p in ("quiet","reset")},
                scaling=max(z["scaling"] for z in readings),
                error=max(c["error"] for c in checks),defect=max(c["defect"] for c in checks))


if __name__=="__main__":
    run("present-veto",PARTS,FILES,evaluate,review)
