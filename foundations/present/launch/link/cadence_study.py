"""Calibrate on integer spacings. Infer age without providing a distance."""
from fractions import Fraction
from itertools import product
import json
from math import isfinite
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .link_study import D, flight

FILES=[*(D/f for f in ("__init__.py","cadence-plan.md","cadence-push.json","contact.cpp","link.cpp",
                       "link_study.py","age.cpp","age.json","test_cadence.py","cadence.cpp")),
       D.parent/"impact/assess.py", "rip_queue/studies/present-cadence.json",
       "rip_queue/recipes/present-cadence-run.json","rip_queue/recipes/present-cadence-score.json"]
PARTS=["tests",*(f"16_1_{i}_full" for i in range(208,273,4)),*(f"32_1_{i}_full" for i in range(208,273)),
       *(f"32_2_{i}_full" for i in range(209,273,8)),
       *(f"32_1_{i}_{c}" for i,c in product(range(209,273,8),("half","reverse","wide","raw")))]
MASKS={"one":[0],"cycles":[0,4,8,12,16],"uneven":[0,3,7,12,16],"quarter":list(range(17))}


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_cadence")
    n,s,i,c=part.split("_")
    output=flight("cadence.cpp",[n,s,i,c]).splitlines()
    values,flags=[],[]
    for line in output:
        key,valid,*r=line.split()
        sample=list(map(float,r))
        if key!="R" or not all(map(isfinite,sample)) or len(sample)!=17:
            raise ValueError("lost quadrant")
        if valid!="1":
            flags.append("missing phase")
        values.append(sample)
    if len(values)!=2:
        raise ValueError("lost launch")
    replay=None
    if int(i)%2==0:
        ref=json.loads((D/"age.json").read_text())["results"][f"{n}_{s}_{int(i)//2}_{c}"]
        replay=max(abs(x-y) for m in (0,1) for x,y in
                   zip(values[m][::4],ref["state"][m]["local"],strict=True))
        if replay>1e-9:
            flags.append("whole returns")
    return dict(values=values,flags=flags,replay=replay)


def interpolate(calibration,q,degree):
    # q counts sixty-fourths. Only the calibrated distance interval is permitted.
    if not 52*64<=q<=68*64 or degree not in (1,3):
        raise ValueError("interpolation domain")
    j=min(68-degree,max(52,q//64-degree//2))
    knots=range(j,j+degree+1)
    weights=[]
    for a in knots:
        v=Fraction(1)
        for b in knots:
            if b!=a:
                v*=Fraction(q-64*b,64*(a-b))
        weights.append(v)
    return [round(sum(w*x for w,x in zip(weights,line))) for line in
            zip(*(calibration[a] for a in knots),strict=True)]


def score(bank,observation,age,indices):
    # Report nearest range and maximum distance for each age. The label is
    # used for scoring alone. Cross-age ties do not earn credit.
    obs=np.asarray(observation)[indices]
    candidates=[]
    for table in bank:
        dist=np.abs(np.asarray([x for r,x in table])[:,indices]-obs).max(axis=1)
        j=int(np.argmin(dist))
        candidates.append([int(dist[j]),table[j][0]])
    a,b=candidates
    guess=None if a[0]==b[0] else int(b[0]<a[0])
    return [guess,candidates[1-age][0]-candidates[age][0],*candidates]


def cohort(s,x,c):
    if s=="2":
        return "other_step"
    if c!="full":
        return "half_start" if c=="half" else c
    return "whole" if x%4==0 else "half" if x%2==0 else "reserved"


def review(rows):
    flags=[]
    def record(k,m):
        return [round(x*1e5) for x in rows[k]["values"][m]]
    train=[{l:record(f"16_1_{4*l}_full",m) for l in range(52,69)} for m in (0,1)]
    if any(v["flags"] for k,v in rows.items() if k.startswith("16_")):
        raise ValueError("invalid calibration")
    banks={d:[[(q,interpolate(t,q,d)) for q in range(52*64,68*64+1)] for t in train] for d in (1,3)}
    scores,decisions={},{}
    for k,row in rows.items():
        if not k.startswith("32_"):
            continue
        _,s,x,c=k.split("_")
        x=int(x)
        group=cohort(s,x,c)
        decisions[k]={}
        for d,mode in ((3,"cubic"),(1,"linear"),(3,"known")):
            table=banks[d]
            if mode=="known":
                table=[[ts[(x-208)*16]] for ts in table]
            for label,idx in MASKS.items():
                key=mode+"_"+label
                totals=scores.setdefault(group,{}).setdefault(key,[0,0,None])
                answers=[]
                for m in range(2):
                    a=score(table,record(k,m),m,idx) if not row["flags"] else [None,None]
                    answers.append(a)
                    totals[0]+=int(a[0]==m)
                    totals[1]+=1
                    if a[1] is not None and (totals[2] is None or a[1]<totals[2]):
                        totals[2]=a[1]
                decisions[k][key]=answers
    qty=scores["reserved"]
    if qty["cubic_quarter"][0]<60:
        flags.append("reserved prediction")
    gain=qty["cubic_quarter"][0]>qty["cubic_cycles"][0]
    return dict(tests=rows["tests"]["tests"],scores=scores,decisions=decisions,
                gain=gain,replay=max(r["replay"] for r in rows.values() if r.get("replay") is not None),
                flags=flags)


if __name__=="__main__":
    run("present-cadence",PARTS,FILES,evaluate,review)
