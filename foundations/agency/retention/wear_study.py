"""Certify a piecewise linear optimum by solving at all candidate corners."""
from fractions import Fraction as F
from itertools import combinations

from . import loan
from .batch import plain, submit, tests
from .flight import execute, replay_check
from .loan_study import PARTS, SITES

HALF = F(1,2)


def score(pieces,p):
    return max(a+b*p for _,_,a,b,*_ in pieces)


def net(t):
    return (1-F(7,8)**t)/2


def solve(z):
    flags,lines,seen = [],{},{}
    base = loan.optimize(z,kind="reserve")["score"]

    def at(p):
        if p not in seen:
            opt = loan.optimize(z,p)
            a,w = [execute(opt,z,x,F(0))["score"] for x in (F(0),F(1))]
            flags.extend([p,*v] for v in replay_check(opt,z,p,F(0)))
            if a+(w-a)*p!=opt["score"]:
                flags.append(["line",p])
            seen[p] = (a,w-a),opt
        return seen[p]

    for p in (F(0),HALF):
        key,val = at(p)
        lines[key] = val
    while True:
        knots = {F(0),HALF}
        for (a,b),(c,d) in combinations(lines,2):
            if b!=d:
                p = (c-a)/(b-d)
                if 0<p<HALF and all(a+b*p>=x+y*p for x,y in lines):
                    knots.add(p)
        added = {}
        for p in sorted(knots):
            key,val = at(p)
            if val["score"]>max(a+p*b for a,b in lines):
                added[key] = val
        if not added:
            break
        lines.update(added)
    cuts = sorted(knots)
    pieces = []
    for lo,hi in zip(cuts,cuts[1:]):
        mid = (lo+hi)/2
        a,b = max(lines,key=lambda line:line[0]+mid*line[1])
        w = lines[a,b]
        pieces.append((lo,hi,a,b,w["code"],w["maps"],w["rules"]))
        if b>0 or a+b*mid!=at(mid)[1]["score"]:
            flags.append(["piece",mid])
    start = score(pieces,F(0))
    if score(pieces,HALF)!=base:
        flags.append("fair noise")
    for p in cuts:
        if not base<=score(pieces,p)<=base+(1-2*p)*(start-base):
            flags.append(["branch bound",p])
    cutoff = next(p for p in cuts if score(pieces,p)==base)
    t = 0 if cutoff<HALF else None
    if t is not None:
        while net(t)<cutoff:
            t += 1
        if score(pieces,net(t))!=base or (t and score(pieces,net(t-1))<=base):
            flags.append("time")
    a,b = at(F(0))[0]
    return dict(flags=flags,z=z,reserve=base,start=start,pieces=pieces,cutoff=cutoff,
                first_tie=t,solves=len(seen),frozen=[a,b],
                frozen_at_tie=None if t is None else a+b*net(t))


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.retention.test_wear")
    return plain(solve(SITES[int(k[1:])]))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    data = [rows[k] for k in PARTS]
    for row,other in zip(data,reversed(data)):
        if [p[:4] for p in row["pieces"]]!=[p[:4] for p in other["pieces"]]:
            flags.append(["reversal",row["z"]])
    return dict(flags=flags,tests=rows["tests"]["tests"],
                cutoffs=[[r["z"],r["cutoff"],r["first_tie"],len(r["pieces"])] for r in data],
                frozen_below=sum(r["first_tie"] is not None and
                                 F(r["frozen_at_tie"])<F(r["reserve"]) for r in data))


if __name__=="__main__":
    submit("wear",PARTS,["damage-plan.md","flight.py","loan_study.py","test_wear.py"],
           evaluate,review)
