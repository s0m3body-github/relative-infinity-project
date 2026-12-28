"""Check the continuum by affine certificates in z and an unlimited-delay bound."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import json
from pathlib import Path

from . import loan
from .flight import execute, replay_check
from .interleave import search, replay
from .wear_study import solve
from .batch import plain, submit, tests

GRID = list(product((0,1,2,3,"tail"),range(8)))
PARTS = [f"c{i}" for i in range(len(GRID))]


def effective(t):
    return F(t,2*(7+t))


def pieces(lo,hi,pick):
    left,right = pick(lo),pick(hi)
    if left==right:
        return [(lo,hi,left)]
    a,b = left
    c,d = right
    x = (a-c)/(d-b)
    if not lo<=x<=hi:
        raise ArithmeticError("support intersection")
    u,v = pick(x)
    if u+v*x>a+b*x:
        first,second = pieces(lo,x,pick),pieces(x,hi,pick)
        if first[-1][2]==second[0][2]:
            l,_,line = first.pop()
            second[0] = l,second[0][1],line
        return first+second
    return [(s,t,line) for s,t,line in ((lo,x,left),(x,hi,right)) if s<t]


def certify(t,i):
    flags,policies = [],{}
    tail = t=="tail"
    kind = "reserve" if tail else "borrow"
    p = F(0) if tail else (1-F(7,8)**t)/2

    @lru_cache(None)
    def pick(z):
        policy = loan.optimize(z,p,kind=kind)
        a,c = [execute(policy,F(u),p,F(0))["score"] for u in (0,1)]
        if a+(c-a)*z!=policy["score"]:
            flags.append(["linear",z])
        policies[a,c-a] = policy
        return a,c-a

    intervals = pieces(F(i,8),F(i+1,8),pick)
    segments,ends = [],{}
    for lo,hi,line in intervals:
        a,b = line
        w = policies[line]
        segments.append([lo,hi,a,b,w["code"],w["maps"],w["rules"]])
        for z in (lo,hi):
            goal = a+b*z
            if z in ends:
                if ends[z][0]!=goal:
                    flags.append(["shared corner",z])
                continue
            trial = loan.optimize(z,p,kind=kind)
            if goal!=trial["score"] or replay_check(trial,z,p,F(0)):
                flags.append(["score",z])
            if tail:
                bound = solve(z)
                if bound["flags"] or bound["reserve"]!=goal:
                    flags.append(["cutoff",z,bound["flags"]])
                values = [bound["cutoff"],bound["first_tie"],bound["pieces"]]
            elif t:
                active = search(z,t,16)
                values = [active["score"],replay(active,z,16,5)["score"],
                          replay(active,z,16,6)["score"]]
                if any(v!=goal for v in values):
                    flags.append(["switching",z,active])
            else:
                values = []
            ends[z] = [goal,*values]
    return dict(flags=flags,t=t,interval=i,segments=segments,corners=ends)


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.retention.test_limit")
    t,i = GRID[int(k[1:])]
    row = certify(t,i)
    if t=="tail":
        row["four"] = certify(4,i)
        row["flags"].extend(row["four"]["flags"])
    return plain(row)


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    report,checked = {},0
    old = json.loads((Path(__file__).parent/"issued/limit.json").read_text())["results"]
    for k in PARTS:
        for point,values in old[k]["corners"].items():
            z = F(point)
            if not any(F(l)<=z<=F(r) and F(x)+F(y)*z==F(values[0])
                       for l,r,x,y,*_ in rows[k]["segments"]):
                flags.append(["archive",k,point])
            checked += 1
    for t in (0,1,2,3,4,"tail"):
        selected = [rows[k]["four"] if t==4 else rows[k] for k in PARTS
                    if rows[k]["t"]==("tail" if t==4 else t)]
        segments = [s for item in selected for s in item["segments"]]
        last,prev = F(0),None
        corners = {}
        for item in selected:
            for z,values in item["corners"].items():
                if z in corners and values!=corners[z]:
                    flags.append(["boundary",t,z])
                corners[z] = values
        for l,r,x,y,*_ in segments:
            lo,hi,a,b = map(F,(l,r,x,y))
            if (lo!=last or lo>=hi or (prev is not None and b<prev)
                    or a+b*lo!=F(corners[l][0]) or a+b*hi!=F(corners[r][0])):
                flags.append(["coverage",t,l,r])
            last,prev = hi,b
        if last!=1:
            flags.append(["end",t])
        report[str(t)] = dict(corners=len(corners),lines=len({tuple(v[2:4]) for v in segments}),
                              matched=corners["0"][0],independent=corners["1/2"][0])
    peak = max(F(data[1]) for data in corners.values())
    time = None if peak==F(1,2) else 0
    if time is not None:
        while effective(time)<peak:
            time += 1
    return dict(flags=flags,tests=rows["tests"]["tests"],bounds=report,former_corners=checked,
                worst=str(peak),where=sorted(z for z,d in corners.items() if F(d[1])==peak),
                static_tie=max(d[2] for d in corners.values()),guaranteed_tie=time)


if __name__=="__main__":
    submit("limit",PARTS,["damage-plan.md","limit-plan.md","ridge-plan.md","issued/limit.json",
           "loan_study.py","wear_study.py","flight.py","interleave.py",
           "test_limit.py"],evaluate,review)
