"""Separate causal sensitivity from a change of numerical implementation."""
from itertools import product
from pathlib import Path
import json
import subprocess
import tempfile
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D=Path(__file__).parent
FILES=[*(D/f for f in ("__init__.py","contact-plan.md","contact-push.json","link.cpp","link.json",
                        "test_cone.py","cone.cpp")), "rip_queue/studies/present-cone.json",
       "rip_queue/recipes/present-cone-run.json","rip_queue/recipes/present-cone-score.json"]

PARTS=["tests", *(f"{n}_{s}_{mode}_{j}" for n,s,mode in
                  product((8,16,32),(1,2),("native","strict"))
                  for j in range(5 if n<=16 and s==2 else 1))]


def replay(source, mode, pairs):
    base=Path("build/impact")
    base.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=base) as tmp:
        exe=Path(tmp)/"audit"
        flags=["-march=native","-fopenmp-simd"] if mode=="native" else ["-ffp-contract=off"]
        subprocess.run(["g++","-std=c++17","-O3",*flags,str(D/source),"-o",str(exe)],check=True)
        return [subprocess.check_output([str(exe),*map(str,args)],text=True).splitlines()
                for args in pairs]


def history(lines):
    h=[[float(y) for y in line.split()[1:]] for line in lines if line.startswith("R ")]
    if [r[0] for r in h]!=list(range(145)):
        raise ValueError("lost observations")
    return [r[1:] for r in h]


def difference(a,b,end):
    values=[max(abs(x-y) for x,y in zip(p[:3],q[:3],strict=True))
            for p,q in zip(a,b,strict=True)]
    return dict(first=next((i for i,x in enumerate(values) if x),None),
                before=max(values[:end]),peak=max(values))


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_cone")
    gn,gs,mode,_=part.split("_")
    n,s=int(gn),int(gs)
    end=36//s
    output,=replay("cone.cpp",mode,[(n,s)])
    _,checked,miss,first,peak,bad=output.pop().split()
    if len(output)!=290:
        raise ValueError("truncated evidence")
    a,b=(history(output[j::2]) for j in (0,1))
    original=replay("link.cpp",mode,[(n,s,56,90,m,"live") for m in (0,1)])
    x,y=map(history,original)
    old=json.loads((D/"link.json").read_text())["results"]
    sources=[old[f"{n}_{s}_56_90_{i}_live"]["receive"] for i in (0,1)]
    flags=[]
    if int(miss) or int(bad)!=1 or int(first)<n*36 or float(peak)<1e-6:
        flags.append("dependency")
    if difference(x,y,end)["before"] or difference(a,b,end)["before"]:
        flags.append("paired")
    return dict(checked=int(checked),misses=int(miss),first=int(first),peak=float(peak),
                injected=int(bad),original=[difference(u,v,end) for u,v in zip(sources,(x,y))],
                paired=[difference(u,v,end) for u,v in zip((a,b),(x,y))],
                at_zero=x[0],at_one=x[1],flags=flags)


def review(rows):
    groups={}
    for n in (8,16):
        for mode in ("native","strict"):
            rs=[r for k,r in rows.items() if k.startswith(f"{n}_2_{mode}_")]
            groups[f"{n}_{mode}"]=[[r["original"][i]["before"] for i in (0,1)] for r in rs]
    cases=[r for p,r in rows.items() if p!="tests"]
    return dict(tests=rows["tests"]["tests"],groups=groups,
                checks=sum(r["checked"] for r in cases),misses=sum(r["misses"] for r in cases),
                detections=sum(r["injected"] for r in cases),flags=[])


if __name__=="__main__":
    run("present-cone",PARTS,FILES,evaluate,review)
