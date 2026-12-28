"""One-unit detector precision. Evaluate all individual edits and exact joint feasibility."""
import json
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import cadence_study as calc
from .rescore_study import nearest, newton
from .link_study import D

FILES=[*calc.FILES,*(D/f for f in ("cadence_study.py","cadence-original.json","rescore.json",
        "rescore_study.py","margin-plan.md","margin-push.json","test_margin.py")),
       "rip_queue/studies/present-margin.json","rip_queue/recipes/present-margin-run.json",
       "rip_queue/recipes/present-margin-score.json"]
PARTS=["tests","cohorts",*map(str,range(8))]


def witness(good,bad,x,q):
    """Integer L-infinity radius one. q=0 allows a tie, q=1 requires a strict reversal."""
    def delta(y):
        return max(abs(a-b) for a,b in zip(x,y,strict=True))
    high=min(map(delta,good))+1-q
    for target in bad:
        d=delta(target)
        for radius in range(max(0,d-1),min(d+1,high)+1):
            # For each coordinate pick a value close to the rival. At least one
            # coordinate must exclude each correct template from its open ball.
            required=radius+q
            pending={0:[]}
            for i,(a,b) in enumerate(zip(x,target,strict=True)):
                choices={}
                for u in (a-1,a+1,a):
                    if abs(u-b)>radius:
                        continue
                    mask=sum(1<<j for j,t in enumerate(good) if abs(u-t[i])>=required)
                    choices[mask]=u
                pending={old|mask:prefix+[v] for old,prefix in pending.items()
                         for mask,v in choices.items()}
            if (1<<len(good))-1 in pending:
                return pending[(1<<len(good))-1]
    return None


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_margin",__package__+".test_cadence",__package__+".test_rescore")
    rows=json.loads((D/"cadence-original.json").read_text())["results"]
    issued=json.loads((D/"rescore.json").read_text())["results"]["score"]["decisions"]
    if part=="cohorts":
        r=calc.review(rows)
        if r["decisions"]!=issued:
            raise ValueError("classification changed")
        return dict(scores=r["scores"],flags=r["flags"])

    def read(key,m):
        return [round(1e5*v) for v in rows[key]["values"][m]]
    banks=[]
    for m in (0,1):
        inputs={i:read(f"16_1_{i*4}_full",m) for i in range(52,69)}
        banks.append([(q,newton(inputs,q,3)) for q in range(52*64,68*64+1)])
    vectors=[[v for q,v in table] for table in banks]
    cases={}
    for pos in range(209+int(part)*8,217+int(part)*8,2):
        k=f"32_1_{pos}_full"
        for m in (0,1):
            x=read(k,m)
            original=nearest(banks,x,m,range(17))
            if original!=issued[k]["cubic_quarter"][m] or original[0]!=m:
                raise ValueError("baseline changed")
            edits=[]
            for j in range(17):
                for sign in (-1,1):
                    y=x.copy()
                    y[j]+=sign
                    edits.append(y)
            distances=[]
            for table in vectors:
                a=np.asarray(table)
                distances.append(np.array([np.abs(a-y).max(axis=1).min() for y in edits]))
            margins=(distances[m^1]-distances[m]).tolist()
            errors=[]
            for j,v in enumerate(margins):
                if v<=0:
                    replay=nearest(banks,edits[j],m,range(17))
                    if replay[1]!=v:
                        raise ValueError("edit")
                    errors.append([j//2,edits[j][j//2]-x[j//2],replay])
            joint=[]
            for strict in (0,1):
                y=witness(vectors[m],vectors[m^1],x,strict) if original[1]<=2 else None
                if y is not None:
                    check=nearest(banks,y,m,range(17))
                    if check[1]>-strict or max(abs(a-b) for a,b in zip(y,x))>1:
                        raise ValueError("joint witness")
                    joint.append([[a-b for a,b in zip(y,x)],check])
                else:
                    joint.append(None)
            if errors and not joint[0] or min(margins)<0 and not joint[1]:
                raise ValueError("inconsistent screens")
            cases[f"{pos}_{m}"]=dict(original=original,margins=margins,errors=errors,joint=joint)
    return dict(cases=cases,flags=[])


def review(rows):
    results={k:v for p,r in rows.items() if p.isdigit() for k,v in r["cases"].items()}
    assert len(results)==64
    margins=[d for r in results.values() for d in r["margins"]]
    return dict(tests=rows["tests"]["tests"],scores=rows["cohorts"]["scores"],
                edits=len(margins),ties=margins.count(0),reversals=sum(d<0 for d in margins),
                joint=[[k for k,v in sorted(results.items()) if v["joint"][s]] for s in (0,1)],
                flags=[])


if __name__=="__main__":
    run("present-margin",PARTS,FILES,evaluate,review)
