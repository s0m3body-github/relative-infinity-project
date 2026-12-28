"""Two formulations of driven switching with unchanged mechanical memory inputs."""
from itertools import product

import numpy as np

from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ..quench import MODES, robust, read
from .crossing import E0, Track, NoCrossing, along, timed, project, interpret
from .releases import D, ARCHIVE, archive, inputs, counts, matrix, original

PROFILES=("cubic","quintic","loop")
DURATIONS={"short":1/256,"sixteenth":1/16,"quarter":.25,"half":.5,"one":1.,"two":2.,
           "four":4.,"eight":8.,"long":16.}
GROUPS=("known","previous","extra","quiet","reset","training","mesh")
PARTS=["tests","baseline",
       *["_".join(p) for p in product(MODES,PROFILES,DURATIONS)],
       *["_".join(p) for p in product(("full","blocks"),GROUPS)],
       *[k+"_cubic_one" for k in ("null","odd","even","reversed")]]
FILES=[*ARCHIVE,*(D/f for f in ("__init__.py","protocol.md","push.json","test_crossing.py",
                               "crossing.py","releases.py")),
       D.parent/"quench.py",D.parent/"orbit.py","rip_queue/studies/present-crossing.json",
       "rip_queue/recipes/present-crossing-run.json","rip_queue/recipes/present-crossing-score.json"]


def baseline():
    flags=[]
    records={}
    for group in ("reserved",*GROUPS[:-1]):
        keys,x,offset=inputs(group)
        for family in MODES:
            w=np.rint(matrix(family)*2048).astype(np.int64)
            change=original(x,matrix(family))
            pred=interpret(np.rint(change))
            observed=[]
            for j,k in enumerate(keys):
                row=archive("work")[k if group=="reserved" else group]["records"][k]
                for i,s in enumerate(row):
                    saved=s[family]
                    idx=2*j+i
                    v=np.array(archive("work")[k]["flight"][i]["release"]) if group=="reserved" else x[idx]/1e5
                    labels=[int(pred[idx]),robust(v,w),int(interpret(np.rint(change[idx]+offset[idx])))]
                    if labels!=[saved["answer"],saved["guaranteed"],saved["pooled"]] or read(saved["energy"])!=labels[0]:
                        flags.append([group,k,family,i])
                    observed.append(labels)
            records[group+"_"+family]=[counts(z) for z in np.array(observed).T]
    return dict(records=records,flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_crossing")
    if part=="baseline":
        return baseline()
    name,*p=part.split("_")
    group=p[0] if len(p)==1 else "reserved"
    shape,delay=p if len(p)==2 else ("cubic","one")
    tau=DURATIONS[delay]
    a=matrix(name)
    track=Track(shape,a)
    keys,x,offset=inputs(group)
    flags=[]
    n=max(96,int(tau*80))
    try:
        low=along(x,track,tau,n)
        fine=along(x,track,tau,2*n)
        check=timed(x,track,tau,2*n)
    except NoCrossing as err:
        return dict(flags=[str(err)],failed=True)
    labels=interpret(project(fine))
    old=original(x,a)
    compare=np.array([max(abs(fine.work-s.work)) for s in (low,check)])
    delta=max(abs(fine.time-check.time))
    defect=max(max(abs(s.defect)) for s in (check,fine))
    if max(*compare,defect)>.01 or np.any(interpret(project(check))!=labels):
        flags.append("numerics")
    if group=="reset" and not np.array_equal(fine.work[::2],fine.work[1::2]):
        flags.append("reset")
    if (name=="null" or (name=="energy" and shape=="loop")) and np.any(labels!=-1):
        flags.append("zero")
    controls={}
    if shape=="cubic" and delay=="one" and group=="reserved":
        alt=timed(x,track,tau,2*n,mass=4.,length=.5*np.sqrt(2*E0))
        no=timed(x,track,tau,2*n,react=False)
        same=max(abs(alt.work-check.work))
        if same>1e-6 or max(abs(alt.time-check.time))>1.e-9 or np.any(project(no)):
            flags.append("apparatus")
        controls=dict(scale=float(same),omit=float(max(abs(no.defect))),
                      omitted_decisions=counts(interpret(project(no))))
    return dict(flags=flags,keys=keys,work=fine.work.tolist(),duration=fine.time.tolist(),
                labels=labels.tolist(),score=counts(labels),
                pooled=counts(interpret(np.rint(fine.work+offset))),
                different=int(np.sum(labels!=interpret(np.rint(old)))),
                work_limit=float(np.max(abs(fine.work))),smallest=float(np.min(fine.minimum)),
                discrepancy=compare.tolist(),timing=float(delta),defect=float(defect),controls=controls)


def review(rows):
    flags=[]
    cases={k:r for k,r in rows.items() if k not in ("baseline","tests")}
    if any(v.get("failed") for v in cases.values()):
        return dict(flags=["incomplete transit"])
    if rows["baseline"]["records"]["reserved_blocks"][0]!=[110,1]:
        flags.append("original")
    if rows["full_cubic_short"]["score"][0]<124:
        flags.append("short forecast")
    if not rows["full_cubic_one"]["different"]:
        flags.append("unit forecast")
    if rows["full_cubic_eight"]["score"][0]>=112:
        flags.append("slow forecast")
    if rows["position_loop_one"]["score"][1]==128:
        flags.append("temporary work")
    table={f"{m}_{p}":[rows[f"{m}_{p}_{t}"]["score"] for t in DURATIONS]
           for m,p in product(MODES,PROFILES)}
    miss={}
    for m in ("blocks","full"):
        mesh=rows[m+"_mesh"]
        miss[m]=[mesh["work"][mesh["keys"].index(f"{n}_75")*2] for n in (16,32,48,64,80,96,128)]
    return dict(flags=flags,tests=rows["tests"]["tests"],table=table,mesh=miss,
                largest_check=max(max(v["discrepancy"]) for v in cases.values()),
                timing=max(v["timing"] for v in cases.values()),
                defect=max(v["defect"] for v in cases.values()),
                smallest=min(v["smallest"] for v in cases.values()))


if __name__=="__main__":
    run("present-crossing",PARTS,FILES,evaluate,review)
