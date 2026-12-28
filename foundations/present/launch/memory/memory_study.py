"""Compare passive and reciprocal local records under unknown source and distance."""
from itertools import product
import json
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .measure import D, trial
from .decision import build, classify, rotate, features

FILES=[*(D/f for f in ("__init__.py","protocol.md","push.json","memory.cpp","measure.py",
                        "decision.py","test_memory.py")),
       *(D.parent/"link"/f for f in ("age.cpp","contact.cpp","link.cpp","age.json","cadence-original.json")),
       D.parent/"impact/assess.py","rip_queue/studies/present-memory.json",
       "rip_queue/recipes/present-memory-run.json","rip_queue/recipes/present-memory-score.json"]
TRAIN=[f"16_{i}_{a}_normal" for i,a in product(range(416,545,8),(-8,-4,4,8))]
BLIND=[f"32_{i}_{a}_normal" for i,a in product(range(417,544,4),(-7,-5,5,7))]
PRIOR=[f"32_{i}_8_normal" for i in range(418,544,4)]
CONTROLS=[f"32_{l}_{a}_normal" for l,a in product((448,504),(-8,8,0))]
CONTROLS+=[f"32_454_{a}_normal" for a in (-8,0)]
CONTROLS+=[f"32_{l}_{a}_{k}" for l,a,k in
           product((448,454,504),(-8,8),("weak","strong","omit","reset"))]
CONTROLS+=[f"64_{l}_{a}_normal" for l,a in product((448,454,504),(-8,8))]
CONTROLS+=[f"64_{l}_{a}_normal" for l,a in product((417,481,541),(-7,5))]
PARTS=["tests",*TRAIN,*BLIND,*PRIOR,*CONTROLS]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_memory")
    n,l,a,k=part.split("_")
    return trial(int(n),int(l),int(a),k)


def calibrated(rows,read):
    return [{a:np.rint(1e5*np.array([rows[f"16_{i}_{a}_normal"]["states"][m][read]
                                     for i in range(416,545,8)]))
             for a in (-8,-4,4,8)} for m in (0,1)]


def infer(rows,keys):
    output={}
    z=np.tile(np.arange(2),len(keys))
    for read in ("passive","loaded","release"):
        inputs=calibrated(rows,read)
        obs=np.array([rows[k]["states"][m][read] for k in keys for m in (0,1)])
        methods=[("direct",0.)]
        if read=="release":
            methods=[(mode,delay) for mode,delay in product(("direct","moduli","both"),(0.,3.7))]
        for choice in ("old","all"):
            banks=[build(x,choice) for x in inputs]
            for mode,delay in methods:
                label=f"{read}_{choice}_{mode}"+("_wait" if delay else "")
                pred,signed=classify(banks,obs,mode,delay)
                correct=pred==z
                result={}
                for j,k in enumerate(keys):
                    result[k]=[[int(pred[2*j+b]),float(signed[2*j+b]*(1-2*b))] for b in (0,1)]
                output[label]=dict(count=int(sum(correct)),ties=int(sum(pred<0)),
                                   minimum=float(min(signed*(1-2*z))),decisions=result)
    return output


def review(rows):
    flags=[]
    blind=infer(rows,BLIND)
    counts={k:r["count"] for k,r in blind.items()}
    for read in ("passive","release"):
        if counts[read+"_all_direct"]<=counts[read+"_old_direct"]:
            flags.append(["calibration",read])
    if counts["release_all_direct"]<224:
        flags.append("mechanical forecast")
    if counts["release_all_both_wait"]<=counts["release_all_moduli_wait"]:
        flags.append("delay")
    z=np.array([s["release"] for k in BLIND for s in rows[k]["states"]])
    invariant=float(np.max(abs(features(z,"both")-features(rotate(z,3.7),"both"))))
    if invariant>1e-12:
        flags.append("exact waiting invariance")
    replay=[]
    for i in (448,504):
        a=json.loads((D.parent/"link/age.json").read_text())["results"][f"32_2_{i//4}_full"]
        b=rows[f"32_{i}_8_normal"]
        for age in (0,1):
            replay.append(max(abs(x-y) for x,y in
                              zip(a["state"][age]["local"],b["states"][age]["passive"][::4],strict=True)))
    previous=json.loads((D.parent/"link/cadence-original.json").read_text())["results"]
    for i in range(418,544,16):
        for age in (0,1):
            x=previous[f"32_2_{i//2}_full"]["values"][age]
            y=rows[f"32_{i}_8_normal"]["states"][age]["passive"]
            replay.append(max(abs(a-b) for a,b in zip(x,y,strict=True)))
    if max(replay)>1e-9:
        flags.append("earlier instrument")
    state=[s for k in BLIND for s in rows[k]["states"]]
    limits={key:[min(s[key] for s in state),max(s[key] for s in state)]
            for key in ("disturbance","energy","reservoir","work","exchange_error","impulse")}
    drift=[max(s["drift"][j] for s in state) for j in range(3)]
    return dict(tests=rows["tests"]["tests"],prior_error=max(replay),before_rounding=invariant,
                counts=counts,blind=blind,limits=limits,drift=drift,flags=flags)


if __name__=="__main__":
    run("present-memory",PARTS,FILES,evaluate,review)
