"""Locate signed work failures before changing the device. Read only saved release data."""
import json
from pathlib import Path
import tempfile

import numpy as np

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ..impact.assess import binary
from .measure import D, unpack
from .memory_study import calibrated
from .decision import build, classify
from .pair_read import read
from .work_study import FRESH
from .quench import INITIAL

FILES=[*(D/f for f in ("__init__.py","memory.json","memory_study.py","measure.py","decision.py",
                        "hold_study.py","orbit.py","memory.cpp","pair_read.py","pair_study.py",
                        "work_study.py","work.json","work.cpp","quench.py",
                        "audit-plan.md","audit-push.json","test_audit.py")),
       *(D.parent/"link"/f for f in ("age.cpp","contact.cpp","link.cpp")),
       D.parent/"impact/assess.py","rip_queue/studies/present-work-check.json",
       "rip_queue/recipes/present-work-check-run.json","rip_queue/recipes/present-work-check-score.json"]
REPLAY=[f"same{t}" for t in range(16)]
MESH=[f"{n}_{a}" for n in (16,32,48,80,96,128) for a in (-75,-45,45,75)]
PARTS=["tests",*REPLAY,*MESH]


def split(w):
    direction=(-1)**np.arange(16)
    r=direction[:,None]*w*direction[None,:]
    return dict(reversed=r,even=(w+r)//2,odd=(w-r)//2)


def sign(work):
    return int(round(work)<0) if round(work) else -1


def refined(n,a):
    # Reuse the same source with only the pitch literal and include path changed.
    lib=(D/"memory.cpp").read_text().split("int main(")[0]
    lib=lib.replace('"../link/age.cpp"','"'+str((D.parent/"link/age.cpp").resolve())+'"')
    driver=(D/"work.cpp").read_text()
    if driver.count("Experiment lab(64,")!=1:
        raise ValueError("unexpected driver")
    with tempfile.TemporaryDirectory(dir="build") as tmp:
        path=Path(tmp).resolve()/"mesh.cpp"
        path.write_text(lib+driver.replace("Experiment lab(64,",f"Experiment lab({n},"))
        lines=binary(path,[851,a]).splitlines()
    ends=[i+1 for i,line in enumerate(lines) if line.startswith("M ")]
    if len(ends)!=2 or ends[-1]!=len(lines):
        raise ValueError("missing release")
    return [unpack(lines[:ends[0]]),unpack(lines[ends[0]:])]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_audit")
    old=json.loads((D/"work.json").read_text())["results"]
    ms={k:np.array(w,dtype=np.int64) for k,w in old["training"]["weights"].items()}
    machines={**ms,**split(ms["full"])}
    calibration=json.loads((D/"memory.json").read_text())["results"]
    banks=[build(b,"all") for b in calibrated(calibration,"release")]
    large=[b.astype(np.int64)*100 for b in banks]
    out=dict(flags=[],records={})
    same=part in REPLAY
    if same:
        t=4*int(part[4:])
        pairs={k:old[k]["flight"] for k in FRESH[t:t+4]}
    else:
        n,a=part.split("_")
        out["flight"]=refined(n,a)
        pairs={part:out["flight"]}
    for k,pair in pairs.items():
        obs=np.array([s["release"] for s in pair])
        label,margin=classify(banks,obs,"direct")
        scores=[]
        for i,x in enumerate(obs):
            if max(pair[i]["drift"])>=.005:
                out["flags"].append(["field",k,i])
            z=x*1e5
            q=np.rint(z)
            def work(y,w):
                return float(y@w@y)/4096
            work_values={m:work(z,w) for m,w in machines.items()}
            rounded={m:work(q,w) for m,w in machines.items()}
            signs={m:sign(v) for m,v in work_values.items()}
            if same:
                for m,w in ms.items():
                    r=old[k]["records"][k][i][m]
                    if (signs[m]!=r["answer"] or abs((r["energy"]-INITIAL)*1e10-work_values[m])>1e-8):
                        out["flags"].append(["work",k,i,m])
            p=read(x,large)
            answers=dict(**signs,**{m+"_rounded":sign(v) for m,v in rounded.items()},
                         immediate=int(label[i]),paired=p["paired"][3],all_angles=p["64"][3])
            scores.append(dict(answers=answers,work=work_values,rounded=rounded,
                               immediate_margin=float(margin[i])*(1-2*i)))
        out["records"][k]=scores
    return out


def review(rows):
    flags=[]
    records={k:v for t in REPLAY for k,v in rows[t]["records"].items()}
    if set(records)!=set(FRESH):
        raise ValueError("replay")
    scores={}
    for m in records["851_75"][0]["answers"]:
        answers=[(s["answers"][m],i) for pair in records.values() for i,s in enumerate(pair)]
        scores[m]=[sum(x==i for x,i in answers),sum(x<0 for x,_ in answers)]
    if scores["blocks"]!=[110,1] or scores["full"]!=[127,0]:
        flags.append("original")
    grid={}
    for n in (16,32,48,64,80,96,128):
        r=records["851_75"][0] if n==64 else rows[f"{n}_75"]["records"][f"{n}_75"][0]
        grid[str(n)]=[r["work"]["full"],r["work"]["blocks"],r["immediate_margin"]]
        if n>=96 and (r["answers"]["full"]!=1 or r["answers"]["immediate"]!=0):
            flags.append(["mesh forecast",n])
    return dict(flags=flags,tests=rows["tests"]["tests"],scores=scores,mesh=grid)


if __name__=="__main__":
    run("present-work-check",PARTS,FILES,evaluate,review)
