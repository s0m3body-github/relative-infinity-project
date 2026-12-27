"""Check all four-bit records, adaptive autonomous rivals and the cost of a replay."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import log2
from pathlib import Path
import json
from . import late as l, cross as c
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-late"
FILES = [*(D/y for y in ("__init__.py","protocol.md","cross.json","cross.py",
                          "late-plan.md","late-plan-push.json","late.py","test_late.py")),
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
V = (60,64,66,68,70,75,90)
PARTS = ["tests",*(f"case-{v}-{r}-{e}-8" for v in V for r in (4,3,2) for e in (0,1)),
         *(f"case-{v}-4-0-9" for v in V),*(f"game-{j}" for j in (8,9,10,11))]


def game(x):
    # The unconnected instrument can feed either orientation or waste the entire
    # block. It can change its decision on every branch, including after a loss.
    @lru_cache(None)
    def value(left,needed,wins):
        if not needed:
            return F(wins<=0)
        if not left:
            return F(0)
        high = value(left-1,needed-1,wins-1)
        low = value(left-1,needed-1,wins)
        return max(value(left-1,needed,wins),x*high+(1-x)*low,(1-x)*high+x*low)
    flags = []
    n = 0
    for blocks in range(1,13):
        for k in range(1,blocks+1):
            for h in range(k+1):
                n += 1
                if value(blocks,k,h)!=1-l.cdf(k,x,h-1):
                    flags.append([blocks,k,h])
    return dict(flags=flags,checks=n)


def one(v,r,e,x):
    flags = []
    ref = json.loads((D/"cross.json").read_bytes())["results"][f"case-{v}-{r}-{e}"]
    a,b = F(ref["plus"]),F(ref["minus"])
    d,y = a+b,a/(a+b)
    j = c.pair(F(v,100),F(r,4),F(e,16))
    # No hidden mode, wiring label or selection variable is given to read().
    tally = defaultdict(F)
    law = defaultdict(F)
    for t,p in c.word(j,0).items():
        for z,mode in product(range(2),("source","isolated","leak")):
            raw,switch = l.route(t,z,mode)
            law[mode,switch,raw] += p/2
            tally[mode,l.read(raw,switch)] += p/2
            if l.read(raw,None) or l.read(raw,1-switch)!=-l.read(raw,switch):
                flags.append("setting record")
    if tally["source",1]!=a or tally["source",-1]!=b or tally["isolated",1]!=d/2:
        flags.append("win")
    information = 0
    bias = F(0)
    # Construct the planted tape *before* either round, by its joint law with Z.
    for t in product(range(2),repeat=4):
        marginal = sum(law["source",z,t] for z in range(2))
        for z in range(2):
            p = law["source",z,t]
            if p!=law["leak",z,t] or 2*p!=c.word(j,z)[t]:
                flags.append("flight")
            posterior = p/marginal
            bias = max(bias,posterior)
            information += float(p)*log2(2*posterior)
            sign = l.read(t,z)
            claimed = y if sign==1 else 1-y if sign==-1 else F(1,2)
            if claimed!=posterior or l.route(t,z,"isolated")!=(t,z):
                flags.append("preparation")
    theory = float(d)*(1+float(y)*log2(y)+float(1-y)*log2(1-y))
    if abs(theory-information)>1e-14 or bias!=y:
        flags.append("prior cost")
    schedule = l.cap(x,y,d)
    if schedule is None or schedule["alpha"]>.01 or schedule["beta_if_filled"]>.005:
        flags.append("schedule")
    return dict(flags=flags,flights=len(law),yield_probability=str(d),win=str(y),
                bits=information,limit=str(bias),schedule=schedule)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_late")
    kind,*items = part.split("-")
    if kind=="game":
        return game(F(int(items[0]),16))
    return one(*map(int,items[:3]),F(int(items[3]),16))


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    main = rows["case-64-4-0-8"]
    if main["yield_probability"]!="144/625" or main["win"]!="23/32":
        flags.append("prediction")
    for v in V:
        weak,full = [rows[f"case-{v}-4-0-{x}"] for x in (9,8)]
        if weak["schedule"]["informative"]<full["schedule"]["informative"]:
            flags.append(v)
    return dict(flags=flags,tests=rows["tests"]["tests"],ideal=main,
                checks=sum(r.get("checks",0) for r in rows.values()),
                flights=sum(r.get("flights",0) for r in rows.values()))


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
