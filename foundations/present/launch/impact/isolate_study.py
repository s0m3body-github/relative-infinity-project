"""Audit addition of a common probe on disjoint supports."""
from itertools import product
from math import isfinite
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .assess import HERE as D, binary

FILES=[*(D/f for f in ("__init__.py","assess.py","review/launch_check.cpp","identity.json",
                       "isolate-plan.md","isolate-push.json","isolate.cpp","test_isolate.py")),
         f"rip_queue/studies/present-isolate.json", f"rip_queue/recipes/present-isolate-run.json",
         f"rip_queue/recipes/present-isolate-score.json"]
N=(16,32,64)
PARTS=["tests",*(f"{n}_{w}_{c}_{p}" for n,w,c,p in product(N,(0,1),(0,1),(-1,0,1,2,3)))]


def comparison(a,b,interior,clear):
    flags=[]
    if max(abs(x-y) for x,y in zip(a[:12],b[:12],strict=True))>1e-9:
        flags.append("initial observables")
    if max(abs(x-y) for x,y in zip(a[12:],b[12:],strict=True))>1e-9:
        flags.append("work or impulse")
    if clear and interior!=0.:
        flags.append("interior")
    return flags


def delta(a,b):
    return [a[i]-b[i] for i in (1,2,3,5,6,7)]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_isolate")
    args=list(map(int,part.split("_")))
    raw=binary("isolate.cpp",args)
    if [r[0] for r in raw.splitlines()]!=list("IIDFF"):
        raise ValueError("lost observations")
    a,b,limits,x,y=[list(map(float,r.split()[1:])) for r in raw.splitlines()]
    if not all(map(isfinite,a+b+limits+x+y)) or len(a)!=14 or len(b)!=14:
        raise ValueError("initial quantities")
    flags=comparison(a,b,limits[0],args[2])
    if not limits[1]>0:
        flags.append("missing distinction")
    return dict(initial=[a,b],difference=limits,tracks=[x,y],delta=delta(x,y),flags=flags)


def review(rows):
    flags,examples=[],{}
    for n,w,c in product(N,(0,1),(0,1)):
        z={p:rows[f"{n}_{w}_{c}_{p}"] for p in (-1,0,1,2,3)}
        gaps=[max(map(abs,z[p]["delta"])) for p in z]
        symmetry=max(abs(a-b) for p in (0,1) for i in (0,1)
                     for a,b in zip(z[p]["tracks"][i],z[p+2]["tracks"][1-i]))
        initial=max(abs(a-b) for r in z.values() for a,b in zip(*r["initial"]))
        if gaps[0]>1e-10 or symmetry>1e-9:
            flags.append(["reflection",n,w,c])
        if w and c and max(gaps[1:])<=1e-5:
            flags.append(["no witness",n])
        examples[f"{n}_{w}_{c}"]=dict(gaps=gaps,symmetry=symmetry,mismatch=initial,
                                       input=z[0]["initial"][0][-2:])
    return dict(tests=rows["tests"]["tests"],groups=examples,flags=flags)


if __name__=="__main__":
    run("present-isolate",PARTS,FILES,evaluate,review)
