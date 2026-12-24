"""Cross-check the retarded mode pairing against ten real staggered fields."""
from itertools import product
from pathlib import Path
import sys
import unittest
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import local as l, study

HERE = Path(__file__).parent
SOURCES = {**study.SOURCES, **{k: sha(HERE/k) for k in ("local.md","local.py","test_local.py","check.py")}}


def trials():
    yield "tests"
    for n,w in ((32,16),(64,16),(64,32)):
        places = ("pair","four","old") if n==32 else ("pair","four")
        for args in product(("product","sphere"), places, l.NORMALS, ("half","clock"), l.START):
            yield f"{n}-{w}-"+"-".join(args)


GRID = dict(part=list(trials()))


def run(key):
    if key == "tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_local")
        result = unittest.TextTestRunner().run(suite)
        return dict(ok=result.wasSuccessful(), tests=result.testsRun)
    n,w,*params = key.split("-")
    return l.trial(int(n),int(w),*params)


def score():
    data,ids = collect("world-turn-local-run",GRID,lambda x: x["sources"]==SOURCES)
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] else ["tests"]
    maximum,minimum,displaced,rows = {},{},{},{}
    for (name,), packet in data.items():
        if name == "tests":
            continue
        _,_,_,place,normal,_,start = name.split("-")
        z = packet["row"]
        old = place=="old" and normal!="axis"
        if old:
            displaced[name] = {}
        def check(label, error):
            maximum[label] = max(maximum.get(label,0.),error)
            if error>1.e-10:
                flags.append([name,label])
        for label,error in z["errors"].items():
            if old and label in ("inertia","path","angular"):
                displaced[name][label] = error
            else:
                check(label,error)
        for label,value in z["adverse"].items():
            minimum[label] = min(minimum.get(label,abs(value)),abs(value))
            if abs(value)<=1.e-9:
                flags.append([name,label])
        if normal=="body" and not old:
            if start=="still":
                check("still",z["peak_material_J"])
            elif start=="forward":
                other = data[name.removesuffix(start)+"reverse",]["row"]["J"]
                check("reversal",max(abs(x+y) for x,y in zip(z["J"],other,strict=True)))
        rows[name] = {k:v for k,v in z.items() if k not in ("trajectory","J")}
    return dict(sources=SOURCES,inputs=ids,tests=tests,flags=flags,maximum=maximum,
                minimum_adverse=minimum,displaced=displaced,rows=rows)


if __name__ == "__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        verdict("diagnostic" if z.get("ok",True) else "gap")
    else:
        z = score()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
