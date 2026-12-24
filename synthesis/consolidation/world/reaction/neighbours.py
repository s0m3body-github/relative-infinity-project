"""Compare static force, pulse transfer and rotation of the receivers."""
from itertools import product
from pathlib import Path
import sys
import unittest

from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import lattice as m

HERE = Path(__file__).parent
FILES = ("lattice.md","lattice.py","test_lattice.py","neighbours.py","field.py")
SOURCES = {k:sha(HERE/k) for k in FILES}
RES = (64,128,256,384)
STEPS = (2,3)
SHAPES = ("step","pulse")
GRID = dict(part=["tests",*(f"{name}-{n}-{a}-{shape}" for name,n,a,shape in
             product(m.TABLES,RES,STEPS,SHAPES))])


def run(part):
    if part=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_lattice")
        result = unittest.TextTestRunner().run(suite)
        return dict(ok=result.wasSuccessful(),tests=result.testsRun,
                    checks={k:{p:str(v) for p,v in m.moments(k).items()} for k in m.TABLES})
    name,n,a,shape = part.split("-")
    return m.run(name,int(n),int(a),shape)


def inspect(r):
    times = r["trace"]
    if [q["time"] for q in times]!=[j/16 for j in range(1,9)]:
        raise ValueError("missed instrument read")
    return dict(front=max(abs(z[0]) for q in times if q["time"]<=m.R for z in q["errors"]),
                field=max(abs(z[0]) for q in times for z in q["errors"]),
                force=max(abs(z[1]) for q in times for z in q["errors"]),
                final_field=max(abs(z[0]) for z in times[-1]["errors"]),
                final_force=max(abs(z[1]) for z in times[-1]["errors"]),
                field_split=max(abs(q["errors"][0][0]-q["errors"][1][0]) for q in times),
                force_split=max(abs(q["errors"][0][1]-q["errors"][1][1]) for q in times))


def score():
    data,ids = collect("world-neighbours-run",GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    tests = rows.pop("tests")
    flags = [] if tests["ok"] else ["tests"]
    groups = {}
    for name,a,shape in product(m.TABLES,STEPS,SHAPES):
        key = f"{name}-{a}-{shape}"
        values = [inspect(rows[f"{name}-{n}-{a}-{shape}"]) for n in RES]
        groups[key] = {k:[v[k] for v in values] for k in values[0]}
        for k in ("field","force"):
            if values[-1][k]>=values[-2][k]:
                flags.append((key,k))
    return dict(sources=SOURCES,inputs=ids,tests=tests,flags=flags,
                resolution=RES,groups=groups,grid=rows)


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
