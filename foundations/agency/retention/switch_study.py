"""Exhaust short clocked changes of basis, checking hidden-branch upper bounds."""
from fractions import Fraction as F
from itertools import product

from . import loan
from .batch import plain, submit, tests
from .interleave import search, replay
from .loan_study import SITES

GRID = list(product((16,32,8),SITES))
PARTS = [f"i{i}" for i in range(len(GRID))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.retention.test_interleave")
    d,z = GRID[int(k[1:])]
    full = loan.optimize(z)["score"]
    reserve = loan.optimize(z,kind="reserve")["score"]
    flags,points = [],[]
    for t in (2,3,4):
        value = search(z,t,d)
        p = (1-(1-F(2,d))**t)/2
        fixed = loan.optimize(z,p)["score"]
        bound = reserve+(1-2*p)*(full-reserve)
        if not reserve<=fixed<=value["score"]<=bound:
            flags.append(["range",t])
        if value["count"]!=9*15**(t-1):
            flags.append(["schedules",t])
        replayed = replay(value,z,d,5)
        if replayed!=replay(value,z,d,6) or replayed["score"]!=value["score"]:
            flags.append(["replay",t])
        points.append(dict(**value,t=t,p=p,static=fixed,upper=bound,execution=replayed))
    return plain(dict(flags=flags,z=z,d=d,ideal=full,reserve=reserve,points=points))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    better = []
    regained = []
    sizes = set()
    for k in PARTS:
        r = rows[k]
        other = rows[PARTS[GRID.index((r["d"],1-F(r["z"])))]]
        for a,b in zip(r["points"],other["points"]):
            sizes.add((r["d"],a["t"],a["count"],a["distinct"]))
            if a["score"]!=b["score"]:
                flags.append(["reverse",k,a["t"]])
            if F(a["score"])>F(a["static"]):
                better.append([k,a["t"]])
                if a["static"]==r["reserve"]:
                    regained.append([k,a["t"]])
    return dict(flags=flags,tests=rows["tests"]["tests"],cases=3*len(PARTS),
                sizes=sorted(sizes),improved=better,recovered=regained)


if __name__=="__main__":
    submit("interleave",PARTS,["damage-plan.md","loan_study.py","interleave.py",
           "flight.py","test_interleave.py"],evaluate,review)
