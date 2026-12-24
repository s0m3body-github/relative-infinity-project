"""Cross-check full tensor evolution and retain all adverse changes."""
from itertools import product
from pathlib import Path
import sys
import unittest
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import tensor

HERE = Path(__file__).parent
FILES = ("links.py","release.py","tensor.py","verify_tensor.py","test_tensor.py",
         "tensor.md","../lattice.py")
SOURCES = {k:sha(HERE/k) for k in FILES}
CASES = ((16,0),(32,0),(32,16),(64,0),(64,16),(64,32))
GRID = dict(part=["tests",*(f"{s}-{n}-{w}-{a}" for s,(n,w),a in
                 product(tensor.model.SECTORS,CASES,(2,4)))])


def run(part):
    if part=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_tensor")
        z = unittest.TextTestRunner().run(suite)
        return dict(ok=z.wasSuccessful(),tests=z.testsRun)
    s,n,w,a = part.split("-")
    return tensor.run_tensor(int(n),int(w),s,int(a))


def score():
    data,ids = collect("world-tensor-run",GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    tests = rows.pop("tests")
    flags = [] if tests["ok"] else ["tests"]
    keys = ("calibration","path_error","constraint")
    for k,z in rows.items():
        if max(z[j] for j in keys)>1.e-10 or min(map(abs,z["adverse"].values()))<1.e-9:
            flags.append(k)
    return dict(inputs=ids,sources=SOURCES,grid=rows,flags=flags,tests=tests,
                maximum={j:max(q[j] for q in rows.values()) for j in keys},
                smallest_defect={j:min(abs(q["adverse"][j]) for q in rows.values())
                                 for j in ("momentum","early","trace","double")})


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        z = run(part)
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=z))
        verdict("gap" if part=="tests" and not z["ok"] else "diagnostic")
    else:
        z = score()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
