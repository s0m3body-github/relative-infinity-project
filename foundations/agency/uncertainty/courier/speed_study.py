"""Collect an exact finite list of integer speed classes on both tails."""
from collections import Counter
import json
import numpy as np
from . import speed as s, ballistic_study as parent
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-speeds"
FILES = [*parent.FILES,parent.__file__,*(D/y for y in ("ballistic.json","speed-plan.md",
        "speed-plan-push.json","speed.py","test_speed.py")),
        f"rip_queue/studies/{NAME}.json",
        *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
SHARDS = 56
PARTS = ["tests","inside",*(f"{tag}{i}" for tag in "LR" for i in range(SHARDS))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_speed")
    old = json.loads((D/"ballistic.json").read_bytes())["results"]
    direction = {"L":-1,"R":1}.get(part[0],0)
    if direction:
        start = 6 if direction==1 else 0
        base = [start+direction*j for j in range(int(part[1:]),s.L,SHARDS)]
    else:
        base = list(range(1,6))
    counts = Counter()
    wins = {}
    flags = []
    cells = small = 0
    for v in base:
        for i,(l,r) in enumerate(s.b.cells(v)):
            x = (l+r)/2
            table = s.sector(v,x) if direction else s.direct(v,x)[None,:]
            cells += len(table)
            if -20<=v<=20:
                small += 1
                if not np.array_equal(table[0],s.direct(v,x)):
                    flags.append(["direct",v,i])
                if s.b.route(v,l) is not None:
                    flags.append(["wall",v,i])
            for symbol,kinds in s.marked(table):
                for kind,yes in kinds.items():
                    key = ("mixed" if symbol=="+I" else "polarized")+"-"+kind
                    counts[key] += int(yes.sum())
                    if -20<=v<=20:
                        test = s.witness(v,x,symbol)
                        if (bool(yes[0])!=bool(test[kind]) or
                            yes[0] and old[f"speed{v}"]["tables"][symbol]["mass"][kind]=="0"):
                            flags.append(["small",v,i,symbol,kind])
                    if yes.any():
                        k = int(yes.argmax())
                        speed = v+direction*k*s.L
                        win = [abs(speed),speed,symbol,str(l),str(r),str(x)]
                        wins[key] = min(wins.get(key,win),win)
    return dict(flags=flags,counts=dict(counts),wins=wins,cells=cells,small=small,
                speeds=len(base)*(s.M if direction else 1))


def review(rows):
    runs = [y for k,y in rows.items() if k!="tests"]
    counts = Counter()
    wins = {}
    for trial in runs:
        counts.update(trial["counts"])
        for key,win in trial["wins"].items():
            wins[key] = min(wins.get(key,win),win)
    flags = [k for k,y in rows.items() if y["flags"]]
    speeds = sum(t["speeds"] for t in runs)
    first = sum(t["small"] for t in runs)
    if speeds!=2*s.L*s.M+5 or first!=525 or counts["mixed-copy"]:
        flags.append("cover")
    for key,(_,v,symbol,l,r,x) in wins.items():
        if not s.witness(v,s.F(x),symbol)[key.split("-")[1]]:
            flags.append(key)
    return dict(flags=flags,tests=rows["tests"]["tests"],times=s.L,order=s.M,speeds=speeds,
                cells=sum(t["cells"] for t in runs),replay=first,counts=dict(counts),wins=wins)


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
