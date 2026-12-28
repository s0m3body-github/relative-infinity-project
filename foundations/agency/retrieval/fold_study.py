"""Distinguish guessing the actuator from knowing when to rely on that guess."""
from dataclasses import replace
from fractions import Fraction as F
from itertools import product

from .line import Route, optimize
from .fold import emitted, evidence, solve, replay, value, alignment
from .batch import plain, submit, tests

UNIT = Route(1,1,retention=F(1))
EPS = F(1,65536)
CASES = [(UNIT,v) for v in (F(0),F(1),F(-1),F(6,7)-EPS,F(6,7),F(6,7)+EPS,
                             F(48,49)-EPS,F(48,49),F(48,49)+EPS)]
CASES += [(p,F(1)) for p in (Route(1,1),Route(1,1,retention=F(63,64)),
          Route(2,2,retention=F(63,64)),Route(4,4,retention=F(63,64)),
          replace(UNIT,fee=2),replace(UNIT,s=F(255,256)),replace(UNIT,s=F(31,32)))]
SITES = (F(0),F(1,16),F(1,8),F(1,4),F(5,16),F(1,2),F(1))
GRID = list(product(SITES,range(len(CASES))))
PARTS = [f"f{i}" for i in range(len(GRID))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.retrieval.test_fold")
    z,idx = GRID[int(k[1:])]
    path,v = CASES[idx]
    flags = []
    arms = {}
    seen = {}
    for kind in ("before","blind","after","early"):
        w = solve(z,path,v,kind)
        out = replay(w,z,path,v,kind,0,5)
        for sign,b in product((0,1),repeat=2):
            packets = emitted(path,v,kind,sign,b)
            if packets!=emitted(path,v,kind,0,0):
                flags.append(["sign",kind])
            if replay(w,z,path,v,kind,sign,b+5)!=out:
                flags.append(["execution",kind])
        table = evidence(packets)
        guess = sum(max(table[0,i],table[1,i]) for i in range(4))
        seen[kind] = evidence(packets,True)
        x = alignment(path,v,kind)
        if guess!=(1+F(7,8)*abs(x))/2 or w["trip"]!=value(path,v,kind):
            flags.append(["prediction",kind])
        if out["score"]!=w["score"] or out["paid"]!=w["paid"]:
            flags.append(["compile",kind])
        if kind=="before":
            direct = optimize(z,replace(path,turn=path.retention*v))
            if direct["score"]!=out["score"]:
                flags.append("equivalent coupling")
            winner = w
        arms[kind] = dict(**out,guess=guess,trip=w["trip"],alignment=x)
    if seen["before"]!=seen["after"] or arms["blind"]["score"]!=arms["after"]["score"]:
        flags.append("coarsening")
    if arms["before"]["score"]<arms["after"]["score"]:
        flags.append("information")
    skip = optimize(z,path,"skip")["score"]
    if optimize(z,replace(path,turn=F(0)))["score"]!=skip:
        flags.append("hidden single pass")
    return plain(dict(flags=flags,z=z,case=idx,v=v,retention=path.retention,s=path.s,
                      t=path.t,d=path.distance,fee=path.fee,arms=arms,skip=skip,policy=winner))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report = []
    for i in range(len(CASES)):
        data = [rows[k] for k in PARTS if rows[k]["case"]==i]
        def gains(a,b):
            return sum(F(r["arms"][a]["score"])>F(r["arms"][b]["score"] if b else r["skip"])
                       for r in data)
        report.append([i,gains("before",None),gains("before","after"),
                       gains("early","before"),gains("after",None),gains("early",None)])
    return dict(flags=flags,tests=rows["tests"]["tests"],cases=len(GRID),counts=report)


if __name__=="__main__":
    submit("foldpath",PARTS,["fold-plan.md","fold.py","test_fold.py"],evaluate,review)
