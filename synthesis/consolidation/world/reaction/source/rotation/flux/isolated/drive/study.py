"""Short-lag exact certificates at fixed radii in lattice units."""
import json
from pathlib import Path
import sys
import unittest
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from .. import release
from . import exact

HERE = Path(__file__).resolve().parent
RECIPE = HERE.parents[8]/"rip_queue/recipes/world-drive-exact-run.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = ("protocol.md","test_exact.py","exact.py","study.py","../release.json")
SOURCES = {**{f"../{k}":v for k,v in release.SOURCES.items()},**{k:sha(HERE/k) for k in FILES},
           "drive_recipe":sha(RECIPE)}


def run(key):
    if key=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_exact")
        result = unittest.TextTestRunner(verbosity=2).run(suite)
        return dict(ok=result.wasSuccessful(),tests=result.testsRun)
    return exact.calculate(int(key))


def score():
    data,ids = collect("world-drive-exact-run",GRID,lambda x: x["sources"]==SOURCES)
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] else ["tests"]
    rows,counts,maximum = {},{},0.
    for key in GRID["part"][1:]:
        rows[key] = data[key,]["row"]
        for place,clocks in rows[key].items():
            for step,row in clocks.items():
                maximum = max(maximum,row["error"])
                if row["error"]>1.e-10:
                    flags.append([key,place,step,"sum"])
                for lag,sign in enumerate(row["sign"],start=1):
                    group = counts.setdefault(f"{place}-{step}-{lag}",{"-1":0,"0":0,"1":0})
                    group[str(sign)] += 1
                    if sign*row["fourier"][lag-1]<=0 and sign:
                        flags.append([key,place,step,lag,"sign"])
    if sorted(map(int,rows))!=list(range(4,65)):
        flags.append("missing radii")
    return dict(sources=SOURCES,inputs=ids,tests=tests,flags=flags,maximum=maximum,
                polynomial=list(map(str,(exact.C,exact.B,exact.A))),
                bracket=list(map(str,exact.bracket())),counts=counts,rows=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        fail = (not z["ok"] if key=="tests" else
                any(t["error"]>1.e-10 for w in z.values() for t in w.values()))
    else:
        z = score()
        evidence("summary",z)
        fail = bool(z["flags"])
    verdict("gap" if fail else "diagnostic")
