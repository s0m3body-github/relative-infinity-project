"""Check the reports and rerun selected cases. Run at the repository root."""
import json
from math import isclose
from pathlib import Path
import sys

from rip_queue.data import sha
from . import packet, field, microwave, noise, returns, flux, counter, figure
from .batch import HERE, run, tests

MODULES = dict(packets=packet,field=field,hoi=microwave,noise=noise,
               returns=returns,flux=flux,counter=counter)
ROWS = {
    "packets":("mass1-e2","mass3-e6"),
    "field":("fixed-16-quarter","free-16-dark","free-64-line-wide","fixed-64-low-unit"),
    "hoi":("p141","p110","correlations","hoi-coherent-power"),
    "noise":("SI-shared","printed-cold"),
    "returns":("e2-128-narrow","e2-512-wide"),
    "flux":("e2-512-g16","e2-512-g64"),
    "counter":("L512-g1","L512-g64"),
}
PARTS = ("tests","audit",*(f"{key}_{part}" for key,parts in ROWS.items() for part in parts))
FILES = [HERE/f"mirror-{k}.json" for k in MODULES]
FILES += [HERE/k for k in ("regression.json","figure.py","test_return.py","markers.py")]


def compare(x,y,path=""):
    if isinstance(x,dict) and isinstance(y,dict) and x.keys()==y.keys():
        for k in x:
            compare(x[k],y[k],path+"/"+str(k))
    elif isinstance(x,(tuple,list)) and isinstance(y,list) and len(x)==len(y):
        for i,(a,b) in enumerate(zip(x,y)):
            compare(a,b,path+"/"+str(i))
    elif type(x) is float and type(y) is float:
        if not isclose(x,y,rel_tol=1.e-8,abs_tol=1.e-10):
            raise ValueError(f"{path} changed from {y} to {x}")
    elif x!=y:
        raise ValueError("record differs at "+path)


def read(name):
    return json.loads((HERE/f"mirror-{name}.json").read_bytes())


def audit():
    changed,reviewed,verified = {},{},set()
    for name in (*MODULES,"regression"):
        z = read(name) if name!="regression" else json.loads((HERE/"regression.json").read_bytes())
        for path,expected in z["sources"].items():
            node = Path(path.removeprefix("/project/"))
            actual = sha(node)
            if actual!=expected:
                if name!="returns" or node.name not in ("circulation.py","test_return.py"):
                    raise ValueError("unexpected source change "+str(node))
                changed[str(node)] = dict(old=expected,current=actual)
            else:
                verified.add(str(node))
        if name=="regression":
            if z["flags"] or z["tests"]["tests"]!=997 or len(z["cases"])!=261:
                raise ValueError("unexpected simulator regression")
            continue
        parts = json.loads(Path(f"rip_queue/studies/mirror-{name}.json").read_bytes())["stages"][0]["grid"]["part"]
        if set(parts)!=z["results"].keys() or len(parts)!=len(z["inputs"]):
            raise ValueError("incomplete study "+name)
        recalculated = MODULES[name].review(z["results"])
        compare(recalculated,z["audit"],name)
        adverse = {p:v["flags"] for p,v in z["results"].items() if v["flags"]}
        if recalculated["flags"]:
            adverse["review"] = recalculated["flags"]
        compare(adverse,z["flags"],name+"/flags")
        reviewed[name] = dict(trials=len(parts),retained_flags=sorted(adverse))
    if len(changed)!=2:
        raise ValueError("expected extra flux channels and the new coarse-mesh regression")
    return dict(reports=reviewed,updated_since_first_return=changed,matching_sources=sorted(verified),flags=[])


def evaluate(part):
    if part=="tests":
        return tests("simulator.test_reflector","simulator.test_relational","simulator.test_hoi",
                     *(__package__+".test_"+k for k in ("noise","return","flux","counter")))
    if part=="audit":
        return audit()
    key,case = part.split("_",1)
    if case=="tests":
        raise ValueError("use the current test suite for versioned tests")
    actual = MODULES[key].evaluate(case)
    reference = read(key)["results"][case]
    compare(json.loads(json.dumps(actual,allow_nan=False)),reference,part)
    return dict(matches=True,original_flags=reference["flags"],flags=[])


def review(rows):
    return dict(matches=[p for p in PARTS if rows[p].get("matches")],
                figure=figure.draw(),flags=[])


if __name__=="__main__":
    if sys.argv[1:2]==["--queue"]:
        del sys.argv[1]
        run("mirror-replay",PARTS,FILES,evaluate,review)
    else:
        choices = sys.argv[1:] or ["audit","tests"]
        for p in choices:
            z = evaluate(p)
            print(p,json.dumps(z,indent=2))
            if z["flags"]:
                raise SystemExit("inspect replay failures")
