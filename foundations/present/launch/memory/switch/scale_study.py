"""Replay both length choices against their true reference transit times."""
import json
import numpy as np

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .contact_study import FILES as PARENT, evaluate as corrected
from .crossing import E0, Track, along, timed, project, interpret
from .releases import D, inputs, counts, matrix

NAMES=["position","blocks","full","energy","null","odd","even","reversed"]
PARTS=["tests","mesh",*NAMES,*map(str,range(1,49))]
FILES=[*PARENT,*(D/f for f in ("scale-plan.md","scale-push.json","crossing.json","contact_study.py")),
       "rip_queue/studies/present-length.json","rip_queue/recipes/present-length-run.json",
       "rip_queue/recipes/present-length-score.json"]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_crossing")
    flags=[]
    keys,x,_=inputs("mesh" if part=="mesh" else "reserved")
    if part in NAMES:
        key=part+"_cubic_one"
        saved=json.loads((D/"crossing.json").read_text())["results"][key]
        current=corrected(key)
        t=Track("cubic",matrix(part))
        one=timed(x,t,1.,192)
        matched=timed(x,t,1.,192,mass=4.,length=.5*np.sqrt(2*E0))
        changed=timed(x,t,1.,192,mass=4.,length=2*np.sqrt(2*E0))
        four=timed(x,t,4.,768)
        dw=float(max(abs(changed.work-one.work)))
        if abs(dw-saved["controls"]["scale"])>1e-6 or current["labels"]!=saved["labels"]:
            flags.append("original")
        if current["flags"]:
            flags.append("corrected")
        diffs=[[float(max(abs(a.work-b.work))),float(max(abs(a.time-b.time)))]
               for a,b in ((one,matched),(four,changed))]
        if any(w>1.e-6 or dt>1.e-9 for w,dt in diffs):
            flags.append("matched")
        return dict(flags=flags,original=dw,diffs=diffs,controls=current["controls"],
                    changed=counts(interpret(project(changed))),score=current["score"])
    t=Track("cubic",matrix("full"))
    tau=1/16 if part=="mesh" else int(part)/256
    a=along(x,t,tau,192)
    b=timed(x,t,tau,192)
    error=float(max(abs(a.work-b.work)))
    labels=interpret(project(a))
    if error>.01 or np.any(labels!=interpret(project(b))):
        flags.append("numerics")
    signed=a.work*(-1)**np.arange(len(x))
    j=int(np.argmin(signed))
    return dict(flags=flags,score=counts(labels),minimum=[float(signed[j]),keys[j//2],j%2],
                known=float(a.work[2*keys.index("851_75")]) if part!="mesh" else
                [float(a.work[2*keys.index(f"{n}_75")]) for n in (16,32,48,64,80,96,128)],
                error=error)


def review(rows):
    checks=[d for name in NAMES for d in rows[name]["diffs"]]
    return dict(flags=[],tests=rows["tests"]["tests"],scale=[max(i) for i in zip(*checks)],
                old_gaps=[k for k in NAMES if rows[k]["original"]>1e-6],
                perfect=[i for i in range(1,49) if rows[str(i)]["score"]==[128,0]],
                mesh=rows["mesh"]["known"],short=rows["16"],
                error=max(rows[str(i)]["error"] for i in range(1,49)))


if __name__=="__main__":
    run("present-length",PARTS,FILES,evaluate,review)
