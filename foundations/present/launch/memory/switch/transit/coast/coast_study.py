"""Positive travel, equal forward energy on paired contacts, and a delayed latch."""
from itertools import product
import json
from pathlib import Path

import numpy as np

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ...releases import inputs
from ...spectrum_study import fresh
from ...spectrum import TURN
from ..internal import Contact, residual
from ..veto.veto_study import FILES as ORIGINAL, TRANSIT, HERE as VETO, OLD
from ..veto.risk import score, single, threshold_frontier
from .approach import return_check, plans, settle
from .passage import contacts, measure

HERE=Path(__file__).parent
FILES=[*ORIGINAL,VETO/"veto_study.py",VETO/"veto.json",VETO/"portable.json",
       *(HERE/f for f in ("__init__.py","protocol.md","push.json","test_coast.py",
                          "approach.py","passage.py")),
       "rip_queue/studies/present-coast.json","rip_queue/recipes/present-coast-run.json",
       "rip_queue/recipes/present-coast-score.json"]
GROUPS={p:[f"{p}_{u}_{a}" for u,a in product(range(1686,2167,32),(-70,-50,50,70))]
        for p in (64,96,128)}
CHECK=["quiet","reset","mesh","ambiguous","mistake"]
PARTS=["tests","shape",*CHECK,*OLD,*[k for group in GROUPS.values() for k in group]]
SPEEDS=("99","100","101")
COMBINED=("single","copies","shaped","straight","return","tail","fold","bare")
PAIRED=("return","tail","straight","fold","bare","copies")


def geometry():
    flags=[]
    bounds={}
    for name,m in contacts().items():
        t=Contact(m)
        bound=t.bounds()["gradient"]
        err=residual(t,m)
        bounds[name]=[bound,err]
        if bound>=32 or err>1.e-9:
            flags.append(["shape",name])
    layout={}
    worst=np.zeros(3)
    for name,pair in plans(True).items():
        arms=[]
        for port in pair:
            p=port.path
            if p.back:
                step,speed,depth=return_check(p,1024)
                error=np.abs([step+p.lead/p.speed-p.wait,speed-p.speed,
                              depth+p.lead-p.reach])
                worst=np.maximum(worst,error)
            arms.append(dict(contact=port.contact,path=vars(p),wait=p.wait,
                             offset=p.offset,extent=p.reach/TURN,
                             kinetic=p.energy*(2 if port.contact=="single" else 1),
                             support_impulse=2*p.energy*2*p.speed/(p.speed**2+p.relative**2)
                             if p.back else 0.))
        layout[name]=arms
    if max(worst)>1.e-7:
        flags.append("approach")
    return dict(flags=flags,bounds=bounds,layout=layout,worst=worst.tolist())


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_coast")
    if part=="shape":
        return geometry()
    if part in ("mesh","quiet","reset"):
        keys,x,_=inputs(part)
    elif part in OLD or part in ("ambiguous","mistake"):
        prior=json.loads((VETO/"veto.json").read_text())["results"]
        if part=="mistake":
            keys=[f"{n}_1709_72" for n in (64,128)]
            source=prior
        else:
            keys=prior[part]["keys"]
            source=json.loads((TRANSIT/"internal.json").read_text())["results"]
            if part=="ambiguous":
                source.update(json.loads((TRANSIT/"sweep.json").read_text())["results"])
        x=np.array([v["release"] for k in keys for v in source[k]["flight"]])*1.e5
    else:
        flight=fresh(part)
        keys=[part]
        x=np.array([v["release"] for v in flight])*1.e5
    cfg=plans(part in GROUPS[64])
    if part in OLD or part in CHECK:
        cfg={k:v for k,v in cfg.items() if k.endswith("100") or k in ("cancel","reverse","together")}
    record=measure(x,cfg)
    record["keys"]=keys
    if part not in OLD and part not in CHECK:
        record["flight"]=flight
        if max(max(r["drift"]) for r in flight)>=.005:
            record["flags"].append("drift")
    if part=="reset" and any(v[::2]!=v[1::2] for v in record["readings"].values()):
        record["flags"].append("replacement")
    return record


def records(rows,parts,name):
    return [v for k in parts for v in rows[k]["readings"][name]]


def decisions(rows,parts,name):
    opposed=name.startswith("shaped") or name in ("cancel","reverse","together")
    records_out=records(rows,parts,name)
    if name.startswith("single"):
        return [single(a) for a,_ in records_out]
    result=[]
    for a,b,ta,tb in records_out:
        pointer=settle(a,b,ta,tb,opposed)
        if pointer!=settle(a,b,tb,ta,opposed):
            raise ValueError("arrival information leaked")
        result.append(pointer)
    return result


def compare(rows,parts,name,other):
    a=decisions(rows,parts,name)
    b=decisions(rows,parts,other)
    changed=[i for i,(u,v) in enumerate(zip(a,b,strict=True)) if u!=v]
    words=0
    peak=0.
    for left,right in zip(records(rows,parts,name),records(rows,parts,other),strict=True):
        # The second shaped contact has the opposite orientation.
        reverse=-1 if other.startswith("shaped") else 1
        diffs=[(left[0],right[0]),(left[1],reverse*right[1])]
        words+=int(any(round(x)!=round(y) for x,y in diffs))
        peak=max(peak,*(abs(x-y) for x,y in diffs))
    return dict(changed=changed,word_pairs=words,peak=peak)


def review(rows):
    flags=[]
    common={k:set(range(128)) for k in COMBINED}
    results={}
    for pitch,parts in GROUPS.items():
        labels={k:decisions(rows,parts,k) for k in rows[parts[0]]["readings"]}
        if any(len(v)!=128 for v in labels.values()):
            raise ValueError("lost histories")
        scores={k:score(v) for k,v in labels.items()}
        thresholds=threshold_frontier([round(a) for a,_ in records(rows,parts,"single100")])
        changes={}
        delays={}
        for speed in SPEEDS:
            for k in common:
                common[k].intersection_update(i for i,s in enumerate(labels[k+speed]) if s==(-1)**i)
            baseline="return"+speed
            for k in PAIRED+("shaped",):
                name=k+speed
                z=changes[name]=compare(rows,parts,baseline,name)
                times=records(rows,parts,name)
                delays[name]=[max(max(x[2:]) for x in times),max(abs(x[2]-x[3]) for x in times)]
                if k=="fold" and (z["word_pairs"] or z["peak"]>1.e-7):
                    flags.append(["fold",pitch,speed])
                if k=="tail" and len(z["changed"])>4:
                    flags.append(["tail",pitch,speed])
        if pitch==64:
            for i in ("1","-1"):
                changes["short_error"+i]=compare(rows,parts,"common"+i,"short_error"+i)
        if scores["together"]!=scores["shaped100"] or labels["straight100"]!=labels["return100"]:
            flags.append(["nominal",pitch])
        if (scores["return100"][0]<108 or scores["return100"][2]>2
                or len(changes["shaped100"]["changed"])>8):
            flags.append(["similarity",pitch])
        if scores["reverse"][1]-scores["cancel"][1]<20:
            flags.append(["ordering",pitch])
        results[str(pitch)]=dict(scores=scores,thresholds=thresholds,
                                 changes=changes,delays=delays,
                                 wrong={k:[i for i,y in enumerate(v) if y and y!=(-1)**i]
                                        for k,v in labels.items()})
    if len(common["return"])<100 or len(common["return"])-len(common["straight"])<15:
        flags.append("joint forecast")
    controls={p:{k:decisions(rows,[p],k) for k in rows[p]["readings"]} for p in CHECK}
    idx=[2*rows["mesh"]["keys"].index(f"{n}_75") for n in (16,32,48,64,80,96,128)]
    controls["mesh"]={k:[v[i] for i in idx] for k,v in controls["mesh"].items()}
    if controls["mesh"]["single100"]!=[1]+[-1]*6 or controls["mistake"]["single100"][::2]!=[-1,-1]:
        flags.append("previous errors")
    hard=[v[0] for v in records(rows,["ambiguous"],"single100")[1::2]]
    if any(controls["ambiguous"]["single100"][1::2]) or not max(hard[:2])<0<min(hard[-2:]):
        flags.append("ambiguous")
    earlier={k:score(decisions(rows,OLD,k)) for k in rows[OLD[0]]["readings"]}
    prior=next(s["skew"] for s in json.loads((VETO/"portable.json").read_text())
               if s["id"]=="present-veto.v1")
    for name,setting,kind in (("return100","before_after","duplicate"),
                              ("together","centre_centre","wide"),("cancel","before_after","wide"),
                              ("reverse","after_before","wide")):
        if earlier[name]!=prior[setting][kind]:
            flags.append(["earlier",name])
    # Compare every original pair of marks, including pairs where the pointer stayed empty.
    previous=json.loads((VETO/"veto.json").read_text())["results"]
    for k in OLD:
        src=previous[k]["readings"]
        for name,a,b,u,v in (("return100","before","after","full","copy"),
                             ("cancel","before","after","early","late"),
                             ("reverse","after","before","early","late"),
                             ("together","centre","centre","early","late")):
            for x,y,r in zip(src[a][u],src[b][v],rows[k]["readings"][name],strict=True):
                if [round(x),round(y)]!=list(map(round,r[:2])):
                    flags.append(["earlier marks",k,name])
    checks=[d for r in rows.values() for d in r.get("checks",{}).values()]
    ref=[v for p in GROUPS[64] for v in rows[p]["reference"]]
    return dict(flags=flags,tests=rows["tests"]["tests"],results=results,controls=controls,
                common={k:sorted(v) for k,v in common.items()},earlier=earlier,ambiguous=hard,
                reference=[max(abs(a+b) for a,b,_ in ref),max(abs(a-b) for a,b,_ in ref),
                           max(e for _,_,e in ref)],
                limits=[max(d[k] for d in checks) for k in ("error","defect")],
                conflicts=sum(len(d["mismatch"]) for d in checks))


if __name__=="__main__":
    run("present-coast",PARTS,FILES,evaluate,review)
