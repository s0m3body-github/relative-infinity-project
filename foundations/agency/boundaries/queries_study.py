"""Independent enumeration of experiments, nonlinear laws, and inherited controls."""
from collections import Counter
from itertools import product
import json
from math import comb
from pathlib import Path
from . import queries as q
from .. import prediction_study as previous
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-queries"
LOCAL = ["test_queries.py","queries.py","query-protocol.md","protocol.md",
         "contacts.py","test_contacts.py","issued/contacts.json","issued/test_contacts.py.txt",
         "path.py","test_path.py","recorder.py","test_recorder.py"]
OLD = ["prediction_study.py","prediction.py","forecast.json","test_prediction.py","test_rule.py",
       "test_loop.py","test_time.py","test_clock.py","test_reports.py","test_extension.py",
       "loop.py","rule.py","extension.py","cursor.py","branch_clock.py","reports.py","reports.json"]
FILES = [*(D / p for p in LOCAL),*(D.parent / p for p in OLD),
         f"rip_queue/studies/{NAME}.json",f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]
PARTS = ["tests","earlier"]+[f"{d}-{i}" for d,i in product(range(1,4),range(16))]+[
    f"long-{i}" for i in range(1,10)]+[f"prior-{i}" for i in range(8)]


def families(degree,chunk,ring):
    obstructions = q.obstructions(degree,ring)
    successful = Counter()
    best = None
    diff = []
    for mask in range(chunk<<12,(chunk+1)<<12):
        ok = not any(mask & row==0 for row in obstructions)
        words = [j for j in range(16) if mask>>j&1]
        if q.enough(4,1,degree,words,ring)!=ok:
            diff.append(mask)
        if ok:
            successful[len(words)] += 1
            if best is None or len(words)<len(best):
                best = words
    return dict(obstructions=len(obstructions),successful=dict(successful), example=best,
                errors=len(diff), witness=diff[:1])


def design(degree):
    rows,flags = [],[]
    for radius in range(1,5):
        for n in (3,7,17,65):
            width = min(n,2*radius+1)
            t = q.design(n,radius,degree)
            need = sum(comb(width,k) for k in range(min(degree,width)+1))
            if len(t)!=need or not q.enough(n,radius,degree,t):
                flags.append([n,radius,"insufficient"])
            drops = {0,len(t)//2,len(t)-1}
            for k in drops:
                if q.enough(n,radius,degree,t[:k]+t[k+1:]):
                    flags.append([n,radius,k])
            if degree<width and q.enough(n,radius,degree+1,t):
                flags.append([n,radius,"beyond degree"])
            rows.append([n,radius,len(t),len(drops)])
    return dict(designs=rows,flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(*[__package__+".test_"+k for k in ("queries","contacts","path","recorder")])
    if part=="earlier":
        return tests(*[__package__.rsplit(".",1)[0]+".test_"+k for k in
                       ("prediction","rule","loop","time","clock","reports","extension")])
    tag,index = part.split("-")
    i = int(index)
    if tag=="long":
        return design(i)
    if tag=="prior":
        old = json.loads((D.parent/"forecast.json").read_text())["results"]
        data = {k:previous.compare(k) for k in range(i*8,(i+1)*8)}
        return dict(contexts=sum(z["coverage"] for z in data.values()),
                    flags=[k for k,v in data.items() if old[f"mask-{k}"]!=v])
    cases = {kind:families(int(tag),i,kind=="ring") for kind in ("line","ring")}
    return dict(data=cases,flags=[k for k,v in cases.items() if v["errors"]])


def review(rows):
    if set(rows)!=set(PARTS):
        raise ValueError("Incomplete intervention families")
    flags = [k for k,r in rows.items() if r["flags"]]
    minima = {}
    for kind,d in product(("line","ring"),range(1,4)):
        h,examples = Counter(),[]
        for i in range(16):
            z = rows[f"{d}-{i}"]["data"][kind]
            h.update({int(k):v for k,v in z["successful"].items()})
            if z["example"] is not None:
                examples.append(z["example"])
        size = min(h)
        minima[f"{kind}-{d}"] = [size,h[size],min(examples,key=len)]
        if kind=="line" and size!=(4,7,8)[d-1]:
            flags.append(f"degree-{d}")
    return dict(minima=minima, trials=2*3*65536,
                controls=rows["tests"]["tests"],prior=rows["earlier"]["tests"],
                contexts=sum(r.get("contexts",0) for r in rows.values()),
                designs=sum(len(r.get("designs",[])) for r in rows.values()),flags=flags)


if __name__=="__main__":
    run(NAME, PARTS, FILES, evaluate, review)
