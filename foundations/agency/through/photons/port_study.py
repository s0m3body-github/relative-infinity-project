"""Check the first reduction failure on multiple numerical workers."""
from hashlib import sha256
from pathlib import Path
import json
from .batch import submit,ROOT
from . import units_study as source
from . import single_study as tighter
from .single import compare

PARTS = [str(n) for n in range(15)]


def residuals(a,b,path):
    if isinstance(a,dict):
        if a.keys()!=b.keys():
            raise ValueError(path)
        return [v for k in sorted(a) for v in residuals(a[k],b[k],path+"."+k)]
    if isinstance(a,list):
        return [v for i,(x,y) in enumerate(zip(a,b,strict=True))
                for v in residuals(x,y,path+f".{i}")]
    if a==b:
        return []
    return [(path,a,b)]


def evaluate(k):
    for name in ("lightunits","lightsingle"):
        target = json.loads((ROOT/(name+".json")).read_text())
        for path,digest in target["sources"].items():
            if sha256(Path(path).read_bytes()).hexdigest()!=digest:
                raise ValueError(path)
    rows = {i:source.evaluate(i) for i in ("tests",*source.PARTS)}
    audit = source.review(rows)
    base = json.loads((ROOT/"lightunits.json").read_text())
    diffs = residuals(base["audit"],audit,"input")
    items = [z for i in source.PARTS for z in rows[i]["items"]]
    result = {key:compare(items,j) for j,key in enumerate(("primary","rate","all","all_rate"))}
    separate = residuals(target["audit"]["variants"],result,"ceilings")
    tests = tighter.evaluate("tests")
    flags = list(tests["flags"])
    for path,a,b in diffs+separate:
        if not (isinstance(a,float) and isinstance(b,float) and abs(a-b)<=1e-12):
            flags.append(path)
    return dict(flags=flags,tests=tests["tests"],historical=tighter.differences(base["audit"],audit),
                changes=diffs,ceilings=separate)


def review(rows):
    distinct = sorted(set(json.dumps(z,sort_keys=True) for z in rows.values()))
    return dict(flags=[],tests=rows["tests"]["tests"],variants=[json.loads(s) for s in distinct],
                reductions=len(rows),historical=sum(bool(r["historical"]) for r in rows.values()))


if __name__=="__main__":
    submit("lightport",PARTS,["lightunits.json","lightsingle.json","units_study.py",
            "single_study.py","single.py","../reproduce.py"],evaluate,review)
