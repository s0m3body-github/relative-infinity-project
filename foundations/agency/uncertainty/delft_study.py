"""Replay both original records. Keep the ideal information question separate."""
from itertools import product
from math import isclose
from pathlib import Path
import json
from . import delft as d
from ...local_dynamics.entanglement import bell
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
E = Path(bell.__file__).parent
NAME = "agency-delft"
FILES = [*(D/x for x in ("__init__.py","delft.py","test_delft.py","delft-plan.md",
                         "delft-plan-push.json")),
         *(E/x for x in ("batch.py","bell.py","test_records.py","delft-evidence.json",
                         "data/delft1.csv","data/delft2_new.csv","data/delft2_old.csv")),
         "rip_queue/studies/ent-delft.json",f"rip_queue/studies/{NAME}.json",
         f"rip_queue/recipes/{NAME}-run.json",f"rip_queue/recipes/{NAME}-score.json"]
PARTS = ["tests", *(f"small_{n}_{k}" for n in range(1,5) for k in range(1,n+1)),
         *(f"{c}_{t}_{h}" for c,t,h in product((1,2),(-700,0,700),(3400,3700,4000)))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_delft",bell.__package__+".test_records.Delft")
    c,t,h = part.split("_")
    if c=="small":
        return d.exhaust(int(t),int(h))
    result = bell.run(c,t,h)
    return dict(data=result,flags=[])


def same(a,b):
    if isinstance(a,dict):
        return a.keys()==b.keys() and all(same(v,b[k]) for k,v in a.items())
    if isinstance(a,list):
        return len(a)==len(b) and all(same(x,y) for x,y in zip(a,b))
    if isinstance(a,float):
        return isclose(a,b,abs_tol=1e-12,rel_tol=0.)
    return a==b


def review(rows):
    flags = [k for k,v in rows.items() if v["flags"]]
    scored = bell.reduce({tuple(k.split("_")):v["data"] for k,v in rows.items() if "data" in v})
    original = json.loads((E/"delft-evidence.json").read_text())["files"]["summary.json"]["data"]
    original.pop("inputs")
    if not same(original,scored):
        flags.append("original")
    sensitivity = []
    for row in scored["primary"]:
        n,k = row["n"],row["wins"]
        p = d.base(n,k)
        if not (abs(float(p)-bell.binom.sf(k-1,n,.75))<1e-12 and float(p)<row["p"]):
            flags.append(["tail",n])
        sensitivity.append(dict(n=n,k=k,ideal=float(p),exact=str(p),calibrated=row["p"],
                                bits={str(q):d.price(p,q) for q in d.TARGETS}))
    return dict(flags=flags,tests=rows["tests"]["tests"],existing=scored,
                cells=sum(v.get("cells",0) for v in rows.values()),idealized=sensitivity)


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
