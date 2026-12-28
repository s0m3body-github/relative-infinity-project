"""A signed local transfer, with separate physical and numerical adverse controls."""
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .measure import D, unpack
from .memory_study import BLIND, calibrated
from .pair_study import PRIMARY, EXTRA
from .quench import MODES, INITIAL, fit, mechanism, fire, read, robust

FILES=[*(D/f for f in ("__init__.py","memory.json","memory_study.py","measure.py","decision.py",
                        "hold_study.py","orbit.py","memory.cpp","pair_read.py","pair_study.py",
                        "work-plan.md","work-push.json","test_work.py","twins.json","work.cpp","quench.py")),
       *(D.parent/"link"/f for f in ("age.cpp","contact.cpp","link.cpp")),
       D.parent/"impact/assess.py","rip_queue/studies/present-work.json",
       "rip_queue/recipes/present-work-run.json","rip_queue/recipes/present-work-score.json"]
FRESH=[f"{l}_{a}" for l,a in product(range(835,1091,16),(-75,-45,45,75))]
GROUPS=["training","known","previous","extra","quiet","reset"]
PARTS=["tests",*FRESH,*GROUPS]


def flight(l,a):
    # The earlier translation unit contains an eighth-unit command line.
    # Retain its library verbatim and use a finer driver for this experiment.
    source,main=(D/"memory.cpp").read_text().split("int main(")
    if main.count("Experiment lab(")!=1:
        raise ValueError("unexpected driver")
    base=Path("build/impact")
    base.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=base) as tmp:
        exe=Path(tmp)/"work"
        subprocess.run(["g++","-std=c++17","-O3","-march=native","-fopenmp-simd",
                        "-iquote",str(D),"-x","c++","-","-o",str(exe)],
                       input=source+(D/"work.cpp").read_text(),text=True,check=True)
        lines=subprocess.check_output([str(exe),l,a],text=True).splitlines()
    ends=[i+1 for i,line in enumerate(lines) if line.startswith("M ")]
    if len(ends)!=2 or ends[-1]!=len(lines):
        raise ValueError("lost flight")
    return [unpack(lines[:ends[0]]),unpack(lines[ends[0]:])]


def matrices(rows):
    t=calibrated(rows,"release")
    x=np.array([v for bank in t for a in (-8,-4,4,8) for v in bank[a]])
    y=np.repeat([1.,-1.],68)
    return {f:fit(x,y,f) for f in MODES}


def check_label(x,w):
    # Independent exact check of the signed work, using the represented inputs.
    v=[Fraction(float(z)) for z in x]
    q=sum(int(w[i,j])*v[i]*v[j] for i,j in zip(*np.nonzero(w)))
    y=round(q*10**10/4096)
    return 0 if y>0 else 1 if y<0 else -1


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_work")
    rows=json.loads((D/"memory.json").read_text())["results"]
    ms=matrices(rows)
    devices={f:mechanism(w) for f,w in ms.items()}
    zero=mechanism(np.zeros((16,16),dtype=np.int64))
    out=dict(flags=[],records={},weights={f:w.tolist() for f,w in ms.items()})
    if part in FRESH:
        out["flight"]=flight(*part.split("_"))
        inputs={part:out["flight"]}
    elif part in ("previous","extra"):
        other=json.loads((D/"twins.json").read_text())["results"]
        inputs={k:other[k]["flight"]["states"] for k in (PRIMARY if part=="previous" else EXTRA)}
    else:
        keys={"known":BLIND,"training":[k for k in rows if k.startswith("16_")],
              "quiet":[k for k in rows if k.endswith("_0_normal")],
              "reset":[k for k in rows if k.endswith("_reset")]}[part]
        inputs={k:rows[k]["states"] for k in keys}
    for key,pair in inputs.items():
        scores=[]
        for s in pair:
            x=np.array(s["release"])
            if max(s["drift"])>=.005 or read(fire(x,zero)["energy"])!=-1:
                out["flags"].append(["control",key])
            sample={}
            for name,w in ms.items():
                z=fire(x,devices[name])
                observed=read(z["energy"])
                safe=robust(x,w)
                if (observed!=check_label(x,w) or (safe!=-1 and safe!=observed)
                        or z["defect"]>1e-15):
                    out["flags"].append(["account",key,name])
                sample[name]=dict(**z,answer=observed,guaranteed=safe,
                                  pooled=read(z["energy"]+s["reservoir"]))
            scores.append(sample)
        if part=="reset" and scores[0]!=scores[1]:
            out["flags"].append(["reset",key])
        out["records"][key]=scores
    return out


def summary(pairs):
    result={}
    for name in MODES:
        shots=[(i,r[name]) for pair in pairs for i,r in enumerate(pair)]
        def counts(mode):
            return [sum(r[mode]==i for i,r in shots),sum(r[mode]<0 for _,r in shots)]
        work=[(r["energy"]-INITIAL)*1e10*(1-2*i) for i,r in shots]
        result[name]=dict(right_unknown=counts("answer"),robust=counts("guaranteed"),
                          pooled=counts("pooled"),minimum=min(work),maximum=max(work),
                          defect=max(r["defect"] for _,r in shots),
                          change=min(r["change"] for _,r in shots))
    return dict(n=len(pairs)*2,scores=result)


def review(rows):
    flags=[]
    if any(v["weights"]!=rows["training"]["weights"] for k,v in rows.items() if k!="tests"):
        raise ValueError("inconsistent matrices")
    prev={k:summary(list(rows[k]["records"].values())) for k in GROUPS if k!="reset"}
    new=summary([rows[k]["records"][k] for k in FRESH])
    if new["n"]!=128 or [v["n"] for v in prev.values()]!=[136,256,128,64,6]:
        raise ValueError("counts")
    n=new["scores"]["blocks"]["right_unknown"][0]
    if n<112 or n<=new["scores"]["energy"]["right_unknown"][0]:
        flags.append("work forecast")
    drift=[max(s["drift"][i] for k in FRESH for s in rows[k]["flight"]) for i in range(3)]
    return dict(flags=flags,tests=rows["tests"]["tests"],fresh=new,**prev,
                drift=drift,reset=len(rows["reset"]["records"]))


if __name__=="__main__":
    run("present-work",PARTS,FILES,evaluate,review)
