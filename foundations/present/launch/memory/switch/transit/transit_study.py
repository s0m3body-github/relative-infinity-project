"""Compare clock readings under errors of duration, mass, speed and energy."""
from itertools import product
import json
from pathlib import Path

import numpy as np

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ..balance import classify, split
from ..balance_study import FILES as ORIGINAL, GRID as EARLIER, passage
from ..crossing import E0, Track
from ..releases import D, inputs, counts, matrix, original
from ..spectrum_study import fresh, observe
from ..spectrum import Profile
from .track import Shaped, check, free, target

HERE=Path(__file__).parent
AMP=(-71,-49,49,71)
GRID=[f"64_{l}_{a}" for l,a in product(range(1681,2162,32),AMP)]
FINE=[f"128_{l}_{a}" for l,a in product((1713,2161),AMP)]
SAME=[k.replace("128_","64_",1) for k in FINE]
PRIOR=[f"prior{i}" for i in range(8)]
CHECK=["mesh","quiet","reset","matched"]
PARTS=["tests","shape",*GRID,*FINE,*PRIOR,*CHECK]
FILES=[*ORIGINAL,D/"balance.json",D/"balance_study.py",
       *(HERE/f for f in ("__init__.py","protocol.md","push.json","track.py","test_track.py")),
       "rip_queue/studies/present-transit.json","rip_queue/recipes/present-transit-run.json",
       "rip_queue/recipes/present-transit-score.json"]
RATES=(99,100,101)
WIDE=(95,99,100,101,105)


def releases(part,out):
    if part in PRIOR:
        i=int(part[-1])
        src=json.loads((D/"balance.json").read_text())["results"]
        keys=out["keys"]=EARLIER[i*8:i*8+8]
        return np.array([s["release"] for k in keys for s in src[k]["flight"]])*1.e5
    if part in CHECK:
        out["keys"],x,_=inputs("reserved" if part=="matched" else part)
        return x
    f=out["flight"]=fresh(part)
    if max(max(s["drift"]) for s in f)>=.005:
        out["flags"].append("flight")
    return np.array([s["release"] for s in f])*1.e5


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_track")
    a=target()
    flags=[]
    tracks={str(i):Shaped(a,i) for i in range(3)}
    if part=="shape":
        checks={}
        for name,t in tracks.items():
            error=check(t,a)
            bounds=t.bounds()
            if error>5.e-10 or bounds["stiffness"]>=1:
                flags.append(name)
            checks[name]=dict(error=error,bounds=bounds,
                              departure={str(k):float(np.linalg.norm(free(t,k/100)[0]-a))
                                         for k in (95,99,100,101,105)})
        return dict(flags=flags,checks=checks,target=a.tolist())
    out=dict(flags=flags)
    x=releases(part,out)
    if part in GRID+FINE:
        out["fast"]=observe(x,Track("cubic",matrix("full")),1/16,96,E0,flags)
    tracks["old"]=Profile(a)
    out["linear"]=original(x,a).tolist()
    left,right=split(x,.5)
    results=out["readings"]={}
    limits=[]
    def arm(z,t,speed,energy):
        p,q,metric=passage(z,t,speed,flags,energy,n=1024)
        limits.append(metric)
        return p.work,q.work
    def meter(name,p,q,e,f):
        raw=p[0]-q[0]+(e-f)
        alt=p[1]-q[1]+(e-f)
        sep=np.rint(p[0]+e)-np.rint(q[0]+f)
        if (np.any(classify(np.rint(raw))!=classify(np.rint(alt))) or
                np.any(classify(sep)!=classify(np.rint(p[1]+e)-np.rint(q[1]+f))) or
                np.max(abs(raw-alt))>.01):
            flags.append(["meter",name])
        results[name]=dict(change=[p[0].tolist(),q[0].tolist()],incoming=[e,f],
                           value=raw.tolist(),separate=sep.tolist(),error=float(max(abs(raw-alt))))
    half=E0/2
    for name in (["1","old","0","2"] if part in GRID+PRIOR else ["1"]):
        t=tracks[name]
        if name!="old" and t.bounds()["stiffness"]>=1.:
            flags.append(["unstable",name])
            continue
        neg=Profile(-a) if name=="old" else Shaped(-a,int(name))
        fresh_rates=WIDE if name=="1" else RATES
        rates=fresh_rates if part in GRID+PRIOR else RATES if part in FINE else (100,)
        for k in sorted(rates,key=lambda v:abs(v-100)):
            speed=k/100
            p=arm(left,t,speed,half)
            q=p if part=="matched" else arm(right,neg,speed,half)
            meter(f"{name}_{k}",p,q,half,half)
            if name!="1":
                continue
            if k==100:
                nominal=p
            if k in (99,101):
                en=half*speed**2
                r=arm(left,t,speed,en)
                s=arm(right,neg,speed,en)
                meter(f"mass_{k}",r,s,en,en)
                meter(f"one_{k}",nominal,q,half,half)
                meter(f"bias_{k}",nominal,s,half,en)
        if name=="1" and part in GRID+PRIOR:
            u,v=split(x,.51)
            meter("unequal",arm(u,t,1.,half),arm(v,neg,1.,half),half,half)
    if limits:
        out["limits"]=[max(z[0] for z in limits),max(z[1] for z in limits),min(z[2] for z in limits)]
    if "1_100" in results:
        y=np.array(results["1_100"]["value"])
        if part=="matched" and np.any(y):
            flags.append("equal")
        if part=="reset" and not np.array_equal(y[::2],y[1::2]):
            flags.append("replacement")
    return out


def scores(rows,keys):
    readings=[rows[k] for k in keys]
    def count(values):
        return counts(classify(np.rint(np.concatenate(values))))
    result={"linear":count([r["linear"] for r in readings])}
    if "fast" in readings[0]:
        result["fast"]=count([r["fast"]["work"] for r in readings])
    for name in readings[0]["readings"]:
        for field,suffix in (("value",""),("separate","_two")):
            result[name+suffix]=count([r["readings"][name][field] for r in readings])
    return result


def review(rows):
    flags=[]
    fresh=scores(rows,GRID)
    def worst(name):
        return min(fresh.get(f"{name}_{k}",[-1])[0] for k in RATES)
    if worst("1")<112 or worst("1")<=worst("old"):
        flags.append("forecast")
    known=rows["mesh"]
    mesh=known["readings"].get("1_100")
    values=[v["limits"] for v in rows.values() if "limits" in v]
    return dict(flags=flags,tests=rows["tests"]["tests"],fresh=fresh,prior=scores(rows,PRIOR),
                same=scores(rows,SAME),fine=scores(rows,FINE),
                mesh=[mesh["value"][known["keys"].index(f"{n}_75")*2]
                      for n in (16,32,48,64,80,96,128)] if mesh else [],
                controls={p:scores(rows,[p]) for p in CHECK if p!="mesh"},
                error=max((z[0] for z in values),default=None),
                defect=max((z[1] for z in values),default=None),
                minimum=min((z[2] for z in values),default=None))


if __name__=="__main__":
    run("present-transit",PARTS,FILES,evaluate,review)
