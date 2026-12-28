"""Exact permission sets. Sorting by older damage estimates affects only search order."""
from fractions import Fraction as F
from functools import lru_cache
import json
from pathlib import Path

from .batch import plain, submit, tests
from .calendar import cover, readout
from .gate import Window

PARTS = [f"{k}{h}" for h in range(12,21) for k in "vabc"]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.reliance.test_calendar")
    row = json.loads(Path(__file__).with_name("portmind.json").read_text())["results"][k]
    h,w = row["h"],F(row["w"])
    base = F(7,8)**h
    all_dates = frozenset(range(1,h+1))
    order = sorted(all_dates,key=lambda t:F(row["probe"]["minus_gains"][t-1]))
    @lru_cache(None)
    def value(s):
        return Window(s).run(w,h)
    minimal,maximal,n = cover(order,lambda s:value(s)>base)
    flags = []
    gaps = []
    for family,win in ((minimal,True),(maximal,False)):
        for mask in family:
            z = value(frozenset(mask))
            if (z>base)!=win or z!=readout(h,w,mask):
                flags.append(["second solver",mask])
            if win:
                gaps.append(float(z-base))
    if (value(all_dates)!=F(row["score"]) or value(frozenset())!=base
        or [x[0] for x in minimal if len(x)==1]!=row["probe"]["sufficient"]
        or sorted(all_dates.intersection(*map(set,minimal)))!=row["probe"]["necessary"]):
        flags.append("original")
    if k[0]=="v" and not (len(minimal)==1 and len(minimal[0])==1 and n==1<<(h-1)):
        flags.append("single")
    if k=="a15" and not any(11 not in x for x in minimal):
        flags.append("alternative")
    if k=="c15" and min(map(len,minimal))<2:
        flags.append("complement")
    return plain(dict(flags=flags,h=h,w=w,available=1<<h,winners=n,minimal=minimal,
                      maximal=maximal,gains=gaps,calls=value.cache_info().currsize))


def review(rows):
    return dict(flags=[k for k in PARTS if rows[k]["flags"]],tests=rows["tests"]["tests"],
                cases=len(PARTS),calendars=sum(rows[k]["available"] for k in PARTS),
                endpoints=sum(len(rows[k]["minimal"])+len(rows[k]["maximal"]) for k in PARTS),
                calls=sum(rows[k]["calls"] for k in PARTS),
                exceptions={k:rows[k] for k in PARTS if rows[k]["minimal"]!=rows["v"+k[1:]]["minimal"]})


if __name__=="__main__":
    submit("portvalue",PARTS,["access-plan.md","portmind.json","plans.py","machine.py",
           "edge.py","gate.py","calendar.py","test_calendar.py"],evaluate,review)
