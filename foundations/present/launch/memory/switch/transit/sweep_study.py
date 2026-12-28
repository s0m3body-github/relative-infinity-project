"""No recalibration. Reuse issued readings and solve only the missing flights."""
import json

import numpy as np

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ..releases import counts, matrix, original
from ..spectrum_study import fresh
from .pointer import observe, transit
from .internal import Contact, direct
from .internal_study import HERE, GRID, FINE, RATES, FILES as ORIGINAL

NEW=[k.replace("64_",p+"_",1) for p in ("96","128") for k in GRID
     if k.replace("64_",p+"_",1) not in FINE]
PARTS=["tests",*NEW]
FILES=[*ORIGINAL,*(HERE/f for f in ("internal.json","internal_study.py","mesh-plan.md","mesh-push.json",
                                   "test_mesh.py")),
       "rip_queue/studies/present-sweep.json","rip_queue/recipes/present-sweep-run.json",
       "rip_queue/recipes/present-sweep-score.json"]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_mesh")
    if part not in NEW:
        raise ValueError(part)
    flags=[]
    flight=fresh(part)
    if max(max(z["drift"]) for z in flight)>=.005:
        flags.append("flight")
    a=matrix("full")/4
    t=Contact(a)
    x=np.array([v["release"] for v in flight])*1.e5
    # Interleave the three speeds per release, unlike the original blocked order.
    xs=np.repeat(x,3,axis=0)
    speed=np.tile(RATES,len(x))/100
    low=transit(xs,t,1024,speed)
    high=transit(xs,t,2048,speed)
    two=direct(xs,t,2048,speed)
    limits=[float(max(max(abs(high.kick-low.kick)),max(abs(high.kick-two.difference)))),
            float(max(max(abs(high.defect)),max(abs(two.defect)))),
            float(max(abs(two.p1+two.p2)))]
    if max(limits)>.01 or limits[-1]>1.e-7 or np.any(observe(high.kick)!=observe(two.difference)):
        flags.append("numerics")
    readings={str(k):dict(left=two.p1[i::3].tolist(),right=two.p2[i::3].tolist(),
                          reduced=high.kick[i::3].tolist()) for i,k in enumerate(RATES)}
    return dict(flags=flags,readings=readings,limits=limits,flight=flight,linear=original(x,a).tolist())


def outcomes(values):
    y=observe(values)
    good=y==np.arange(len(y))%2
    return y,good,counts(y)


def audit(all_rows):
    results={}
    base={}
    changed=[]
    survived=np.ones(128,bool)
    for pitch in ("64","96","128"):
        keys=[k.replace("64_",pitch+"_",1) for k in GRID]
        for rate in map(str,RATES):
            readings=[all_rows[k]["readings"][rate] for k in keys]
            value=np.concatenate([v["left"] for v in readings])-np.concatenate([v["right"] for v in readings])
            y,good,score=outcomes(value)
            survived&=good
            signed=value*(-1.)**np.arange(128)
            results[pitch+"_"+rate]=dict(score=score,minimum=float(min(signed)),
                lost=[[GRID[i//2],i%2,float(value[i])] for i in np.flatnonzero(~good).tolist()])
            if pitch=="64":
                base[rate]=(value,y)
            else:
                x,old=base[rate]
                for i in np.flatnonzero(old!=y).tolist():
                    changed.append([pitch,rate,GRID[i//2],i%2,float(x[i]),float(value[i])])
        results[pitch+"_linear"]=dict(score=outcomes(
            np.concatenate([all_rows[k]["linear"] for k in keys]))[2])
    ambiguous=[[k,b] for k,b,w in results["64_100"]["lost"] if not round(w)]
    persistent=[z for z in ambiguous if any([k,b]==z for k,b,_ in results["128_100"]["lost"])]
    return dict(results=results,common=int(sum(survived)),changed=changed,
                ambiguous=ambiguous,persistent=persistent)


def review(rows):
    earlier=json.loads((HERE/"internal.json").read_text())["results"]
    complete={k:earlier[k] for k in GRID+FINE}
    if set(NEW)&complete.keys():
        raise ValueError("duplicate flight")
    complete.update({k:rows[k] for k in NEW})
    out=audit(complete)
    flags=[]
    if out["common"]<120:
        flags.append("all nine")
    if len(out["ambiguous"])!=2 or not out["persistent"]:
        flags.append("ambiguity")
    limits=[max(z["limits"][i] for z in complete.values()) for i in range(3)]
    drift=[max(s["drift"][i] for z in complete.values() for s in z["flight"]) for i in range(3)]
    return dict(flags=flags,tests=rows["tests"]["tests"],limits=limits,drift=drift,**out)


if __name__=="__main__":
    run("present-sweep",PARTS,FILES,evaluate,review)
