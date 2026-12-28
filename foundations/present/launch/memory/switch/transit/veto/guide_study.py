"""Distinguish a geometric rejection of a launch error from an accurate detector."""
import json
from pathlib import Path

import numpy as np

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ...crossing import E0
from ...releases import matrix, inputs
from ..internal import Contact
from ..pointer import transit
from ..internal_study import GRID, RATES
from ..sweep_study import FILES as ORIGINAL, HERE as TRANSIT
from .guide import motion, exit_marks, B, G, dot
from .risk import score

HERE=Path(__file__).parent
FILES=[*ORIGINAL,TRANSIT/"sweep_study.py",TRANSIT/"sweep.json",
       *(HERE/f for f in ("__init__.py","guide-plan.md","guide-push.json","guide.py",
                          "test_guide.py","gate.py","risk.py")),
       "rip_queue/studies/present-guide.json","rip_queue/recipes/present-guide-run.json",
       "rip_queue/recipes/present-guide-score.json"]
GROUPS={p:[f"{p}_{i}" for i in range(32 if p==64 else 16)] for p in (64,96,128)}
CHECK=["mesh","quiet","reset"]
PARTS=["tests",*CHECK,*[k for parts in GROUPS.values() for k in parts]]
EPS=1.e-4


def settings(pitch):
    z=np.zeros(3)
    c=np.ones(3)
    plans={}
    for k in RATES if pitch else (100,):
        plans[str(k)]=(k/100,z,z,G)
        for i in (-1,1):
            plans[f"gradient{i}_{k}"]=(k/100,i*EPS*B,z,G)
    if pitch==64:
        for i in (-1,1):
            plans[f"active{i}"]=(1.,i*EPS*G,z,G)
            plans[f"affine{i}"]=(1.,i*EPS*(B+c),.005*(B-c),G)
            plans[f"tilt{i}"]=(np.cos(EPS),i*np.sin(EPS)*c,z,G)
            for j in range(3):
                plans[f"part{j}_{i}"]=(1.,i*EPS*np.sqrt(3)*np.eye(3)[j],z,G)
            for angle in (.01,.1):
                g=G*np.cos(angle)+B*np.sin(angle)
                plans[f"rotation{angle}_{i}"]=(1.,i*EPS*B,z,g)
    return plans


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_guide")
    flags=[]
    if part in CHECK:
        keys,x,_=inputs(part)
        pitch=0
    else:
        pitch,block=map(int,part.split("_"))
        src=json.loads((TRANSIT/"internal.json").read_text())["results"]
        if pitch!=64:
            src.update(json.loads((TRANSIT/"sweep.json").read_text())["results"])
        m=64//len(GROUPS[pitch])
        keys=[str(pitch)+k[2:] for k in GRID[m*block:m*(block+1)]]
        x=np.array([v["release"] for k in keys for v in src[k]["flight"]])*1.e5
    cfg=settings(pitch)
    v,r,pos,g=(np.repeat(a,len(x),axis=0) for a in map(np.asarray,zip(*cfg.values(),strict=True)))
    xx=np.tile(x,(len(cfg),1))
    t=Contact(matrix("full")/4)
    out=motion(xx,t,2048,v,r,pos,g)
    active=dot(g,r)/3
    def reduced(n):
        return transit(xx,t,n,np.hypot(v,active),np.arctan2(active,v),dot(g,pos)/3)
    lo,hi=reduced(1024),reduced(2048)
    err=float(max(max(abs(lo.kick-hi.kick)),max(abs(out.impulse-hi.kick))))
    defect=float(max(max(abs(out.defect)),max(abs(hi.defect))))
    drift=float(max(abs(out.lost_momentum)))
    if max(err,defect)>.01 or drift>1.e-7:
        flags.append("numerics")
    if np.any(exit_marks(out.impulse)!=exit_marks(hi.kick)):
        flags.append("discrepancy")
    response={}
    diffs=[]
    for i,k in enumerate(cfg):
        s=slice(i*len(x),(i+1)*len(x))
        values=out.impulse[s]
        response[k]=dict(momentum=out.p[s].tolist(),value=values.tolist(),mode=g[s][0].tolist(),
                         separate=dot(g[s],np.rint(out.p[s])).tolist(),
                         kinetic=float(E0*(v[s][0]**2+dot(r[s],r[s])[0]/3)))
        if k.startswith(("gradient","affine")):
            j=list(cfg).index(k.split("_")[-1] if k.startswith("gradient") else "100")
            ref=slice(j*len(x),(j+1)*len(x))
            diffs.append([float(max(abs(values-out.impulse[ref]))),
                          float(np.max(abs(out.x[s]-out.x[ref]))),
                          float(max(abs(out.forward[s]-out.forward[ref])))])
        if part=="reset" and not np.array_equal(values[::2],values[1::2]):
            flags.append("replacement")
        if pitch and k.isdigit():
            old=np.array([a-b for key in keys for a,b in zip(
                src[key]["readings"][k]["left"],src[key]["readings"][k]["right"],strict=True)])
            if max(abs(values-old))>1.e-7 or np.any(exit_marks(values)!=exit_marks(old)):
                flags.append(["previous",k])
    worst=np.max(diffs,axis=0).tolist()
    if max(worst)>1.e-7:
        flags.append("affine")
    return dict(flags=flags,keys=keys,readings=response,limits=[err,defect,drift],worst=worst)


def series(rows,parts,field):
    names=rows[parts[0]]["readings"]
    return {k:exit_marks(np.concatenate([rows[p]["readings"][k][field] for p in parts])).tolist()
            for k in names}


def review(rows):
    flags=[]
    survivors=set(range(128))
    summary={}
    for pitch,parts in GROUPS.items():
        labels=series(rows,parts,"value")
        separate=series(rows,parts,"separate")
        summary[str(pitch)]={k:score(v) for k,v in labels.items()}
        summary[str(pitch)+"_separate"]={k:score(v) for k,v in separate.items()}
        for name,v in labels.items():
            if name.startswith("gradient"):
                if score(v)[:3]!=[126,2,0] or v!=labels[name.split("_")[-1]]:
                    flags.append(["gradient",pitch,name])
                survivors.intersection_update(i for i,s in enumerate(v) if s==(-1)**i)
        if pitch==64:
            for i,n in ((1,85),(-1,88)):
                if score(labels[f"active{i}"])[0]!=n:
                    flags.append(["active",i])
    if len(survivors)!=126:
        flags.append("intersection")
    cases=[row for k,row in rows.items() if k!="tests"]
    known=rows["mesh"]
    return dict(flags=flags,tests=rows["tests"]["tests"],scores=summary,common=len(survivors),
                controls={p:score(series(rows,[p],"value")["100"]) for p in CHECK if p!="mesh"},
                mesh=[known["readings"]["100"]["value"][known["keys"].index(f"{n}_75")*2]
                      for n in (16,32,48,64,80,96,128)],
                limits=np.max([r["limits"] for r in cases],axis=0).tolist(),
                worst=np.max([r["worst"] for r in cases],axis=0).tolist())


if __name__=="__main__":
    run("present-guide",PARTS,FILES,evaluate,review)
