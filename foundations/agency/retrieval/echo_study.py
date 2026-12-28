"""Check the full observable channel before use, then drive the old actuator."""
from collections import Counter
from dataclasses import replace
from fractions import Fraction as F
from itertools import product

from .line import Route, optimize
from .world import check, execute, messages
from .batch import plain, submit, tests

SITES = (F(0),F(15,12614),F(1,16),F(1,8),F(1,4),F(5,16),F(3,8),F(1,2),F(1))
ROUTES = (Route(0,0),Route(1,1),Route(2,1),Route(2,2),Route(1,1,s=F(255,256)),
          Route(2,2,retention=F(63,64)),Route(8,4,retention=F(1)),Route(1,1,"copy"))
GRID = list(product(SITES,range(len(ROUTES))))
PARTS = [f"h{i}" for i in range(len(GRID))]


def observed(path,b):
    joint = Counter()
    for (_,r,y),q in messages(path,b).items():
        joint[r,y] += q
    return tuple(joint[r,y] for r,y in product(range(2),repeat=2))


def ceiling(path):
    return path.success*(F(7,8)+F(7,256)*max(0,7*abs(path.response)-6))


def frozen_value(path):
    return path.success*(F(7,8)+F(7,256)*(7*path.response-6))


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.retrieval.test_echo")
    z,idx = GRID[int(k[1:])]
    root = ROUTES[idx]
    perfect = replace(root,turn=F(1),retention=F(1),s=F(1))
    frozen = optimize(z,perfect,"force")
    skip = optimize(z,root,"skip")["score"]
    h = root.response
    cuts = {F(0),F(1),F(1,2),F(7,8)}
    if h>=F(6,7):
        centre = F(6,7)/h
        cuts.update(x for x in (centre-F(1,65536),centre,centre+F(1,65536)) if x<=1)
    flags,values = [],{}
    for turn in sorted(cuts|{-x for x in cuts}):
        route = replace(root,turn=turn)
        free = optimize(z,route)
        paid = optimize(z,route,"force")
        fixed = execute(frozen,z,route)
        for policy in (free,paid):
            flags.extend([turn,f] for f in check(policy,z,route))
        for b in (0,1):
            if observed(route,b)!=(F(9,32),F(7,32))*2:
                flags.append(["transcript",turn,b])
        if paid["alive"]!=ceiling(route) or fixed["alive"]!=frozen_value(route):
            flags.append(["survival",turn])
        # Correct answer on the qualifying event has probability 121/144.
        if any(w["score"]!=w["alive"]*F(121,144) for w in (paid,fixed)):
            flags.append(["locked task",turn])
        if free["score"]<max(skip,paid["score"]) or (ceiling(route)<=F(7,8) and free["paid"]):
            flags.append(["purchase",turn])
        if turn>0 and free["score"]!=values[-turn]["best"]:
            flags.append(["reverse",turn])
        values[turn] = dict(best=free["score"],paid=free["paid"],forced=paid["score"],
                            frozen=fixed["score"],alive=paid["alive"],births=free["births"])
        if turn==1:
            plan = free
    replay = replace(perfect,source="replay")
    if any(observed(replay,b)!=observed(perfect,b) for b in (0,1)):
        flags.append("fair replacement")
    return plain(dict(flags=flags,z=z,route=idx,skip=skip,h=h,values=values,
                      transcript=observed(perfect,0),policy=plan))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    groups = []
    for i in range(len(ROUTES)):
        select = [k for k in PARTS if rows[k]["route"]==i]
        wins = [k for k in select if F(rows[k]["values"]["1"]["best"])>F(rows[k]["skip"])]
        groups.append(wins)
    if not groups[1] or groups[3]:
        flags.append("one and two edge prediction")
    return dict(flags=flags,tests=rows["tests"]["tests"],strict=groups,
                cases=sum(len(rows[k]["values"]) for k in PARTS))


if __name__=="__main__":
    submit("envtrace",PARTS,["test_echo.py"],evaluate,review)
