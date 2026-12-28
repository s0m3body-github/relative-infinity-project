"""What can delayed phase exchange do at fixed carrier motion?"""
from math import pi
from itertools import product
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .assess import HERE as D
from .coupling import MODES, paths, run_chain

FILES=[*(D/f for f in ("__init__.py","assess.py","follow.md","follow-push.json","carrier.json",
                       "coupling.py","test_coupling.py","refine.cpp","refine.py","refine_study.py")),
         f"rip_queue/studies/present-coupling.json", f"rip_queue/recipes/present-coupling-run.json",
         f"rip_queue/recipes/present-coupling-score.json"]
PARTS=["tests", *(f"{d}_{n}_{s}_{g}" for d,n,s,g in product(
    (56,112,224,448),(8,16,32),(-1,0,1),("both","out")))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_coupling")
    d,n,s,links=part.split("_")
    d,n,s=map(int,(d,n,s))
    x,a=paths(d,s)
    data,flags={},[]
    for mode in MODES:
        for fraction in (90,100,110):
            entry=run_chain(x,a,d,2.328*fraction/100,n,mode,links,0.)
            data[f"{mode}{fraction}"]=entry
            if entry["slowest"]<=0:
                flags.append(["stopped",mode,fraction])
            if s==0 and entry["late"]["rms"]>1e-8:
                flags.append(["rest",mode,fraction])
    if n==16 and s==1:
        for initial in (.25,2*pi):
            data[str(initial)]=run_chain(x,a,d,2.328,n,"E",links,initial)
    return dict(cases=data,flags=flags)


def review(rows):
    flags,examples=[],{}
    worst=step=0.
    for d,links,mode,fraction in product((56,112,224,448),("both","out"),MODES,(90,100,110)):
        key=f"{mode}{fraction}"
        def reading(n,s):
            return rows[f"{d}_{n}_{s}_{links}"]["cases"][key]["late"]["mean"]
        a,b,c=(reading(n,1) for n in (8,16,32))
        worst=max(worst,abs(c+reading(32,-1)))
        step=max(step,abs(c-b))
        r=rows[f"{d}_32_1_{links}"]["cases"][key]
        if fraction==100:
            examples[f"{d}_{links}_{mode}"]=[r["early"]["rms"],r["late"]["rms"],r["late"]["slice"],a,b,c]
            if d==448 and ((mode=="B" and abs(c)<1.) or
                           (mode=="E" and links=="out" and r["late"]["rms"]>=.01)):
                flags.append(["forecast",d,links,mode])
    if worst>1e-9:
        flags.append("reflection")
    return dict(tests=rows["tests"]["tests"],reflection=worst,refinement=step,
                examples=examples,flags=flags)


if __name__=="__main__":
    run("present-coupling",PARTS,FILES,evaluate,review)
