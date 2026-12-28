"""Reserved flight tests of paired oscillator references without supplying a wait."""
import hashlib
import json
from itertools import product

import numpy as np

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .measure import D, trial
from .memory_study import BLIND, calibrated
from .decision import build
from .hold_study import compare
from .orbit import encode
from .pair_read import read

FILES=[*(D/f for f in ("__init__.py","memory.json","memory_study.py","measure.py","decision.py",
                        "hold.json","hold_study.py","orbit.py","memory.cpp","pair_read.py",
                        "pair-plan.md","pair-push.json","test_pair.py")),
       *(D.parent/"link"/f for f in ("age.cpp","contact.cpp","link.cpp")),
       D.parent/"impact/assess.py","rip_queue/studies/present-twins.json",
       "rip_queue/recipes/present-twins-run.json","rip_queue/recipes/present-twins-score.json"]
PRIMARY=[f"{l}_{a}" for l,a in product(range(419,544,4),(-6,6))]
EXTRA=[f"{l}_{a}" for l,a in product(range(419,544,16),(-10,-3,3,10))]
KNOWN=[f"old{i}" for i in range(32)]
PARTS=["tests","control",*PRIMARY,*EXTRA,*KNOWN]
MODES=("16","64","256","paired","broken")


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_pair")
    doc=(D/"memory.json").read_text()
    rows=json.loads(doc)["results"]
    banks=[build(x,"all").astype(np.int64)*100 for x in calibrated(rows,"release")]
    expected=json.loads((D/"hold.json").read_text())["results"]["replay"]["table"]
    if [hashlib.sha256(b.astype("<i8").tobytes()).hexdigest() for b in banks]!=expected:
        raise ValueError("calibration changed")
    out=dict(flags=[],records={})
    if part=="control":
        keys=sorted(k for k in rows if k.endswith(("_reset","_0_normal")))
    elif part in KNOWN:
        i=int(part[3:])
        keys=BLIND[4*i:4*i+4]
    else:
        l,a=map(int,part.split("_"))
        out["flight"]=trial(48,l,a,"normal")
        out["flags"].extend(out["flight"]["flags"])
        keys=[f"48_{part}_normal"]
    raw=json.loads(doc,parse_float=str)["results"] if "flight" not in out else {keys[0]:out["flight"]}
    for key in keys:
        decisions=[]
        for s in raw[key]["states"]:
            v=s["release"]
            data=read(v,banks)
            if "flight" in out:
                data["orbit"]=compare(encode(v),banks,404)
            if any(x!=-1 and x!=y for x,y in zip(data["64"],data["paired"],strict=True)):
                out["flags"].append(["guarantee",key])
            decisions.append(data)
        out["records"][key]=decisions
        if key.endswith("_reset") and decisions[0]!=decisions[1]:
            out["flags"].append(["identical state",key])
    return out


def summary(pairs):
    ans={}
    truth=np.tile(np.arange(2),len(pairs))
    for mode in MODES:
        y=np.array([v[mode] for pair in pairs for v in pair])
        ans[mode]=dict(right=(y==truth[:,None]).sum(axis=0).tolist(),
                       unresolved=(y==-1).sum(axis=0).tolist())
    if "orbit" in pairs[0][0]:
        labels=[v["orbit"]["answer"] for pair in pairs for v in pair]
        ans["orbit"]=dict(right=int(np.sum(labels==truth)),unresolved=labels.count(-1))
    return ans


def review(rows):
    flags=[]
    def group(parts,size):
        pairs=[v for k in parts for v in rows[k]["records"].values()]
        if len(pairs)!=size:
            raise ValueError("missing flights")
        return summary(pairs)
    primary=group(PRIMARY,64)
    scores=primary["64"]["right"]
    if scores[-1]<112 or scores[-1]<=scores[0]:
        flags.append("eight references")
    adverse=primary["broken"]
    if adverse["right"][-1]+adverse["unresolved"][-1]>=128:
        flags.append("mismatch forecast")
    controls=rows["control"]["records"]
    quiet=summary([v for k,v in controls.items() if k.endswith("_0_normal")])
    drifts={name:[max(s["drift"][i] for k in keys for s in rows[k]["flight"]["states"])
                  for i in range(3)] for name,keys in (("primary",PRIMARY),("extra",EXTRA))}
    return dict(flags=flags,tests=rows["tests"]["tests"],primary=primary,extra=group(EXTRA,32),
                known=group(KNOWN,128),quiet=quiet,drifts=drifts,
                reset=sum(k.endswith("_reset") for k in controls))


if __name__=="__main__":
    run("present-twins",PARTS,FILES,evaluate,review)
