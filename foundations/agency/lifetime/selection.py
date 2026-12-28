"""Search all first policies with ordinary reserve readout, then allow full recall."""
from collections import Counter
from fractions import Fraction as F
from math import gcd
import json
from pathlib import Path

from .cell import D
from .forward import visible
from .mark import RULES
from .planner import Planner


def targeted(orientation):
    return tuple((r,1,y,0 if orientation=="constant" else
                  int(orientation=="prefer1") ^ r ^ y) for r in (0,1) for y in (0,1))


def pools(cell,rule,read):
    mass = Counter()
    for r,f,y,c in rule:
        key = {"all":(r,y),"hit":y,"none":0}[read]
        for k in (0,1):
            branches = visible(6,3,8,k,cell.gates[0],(r,f,y,c))
            for (e,m),n in branches.items():
                mass[e,m,key,k] += n
    return [(e,m,mass[e,m,z,0],mass[e,m,z,1]) for e,m,z in {u[:3] for u in mass}]


def filtered(cell,orientation):
    groups = pools(cell,targeted(orientation),"none")
    n = sum(x+y for _,_,x,y in groups)
    return F(n,2*D),F(sum(x for _,_,x,_ in groups),n)


def remaining(cell,rule,read,h,replace=False):
    value = F(0)
    for e,m,x,y in pools(cell,rule,read):
        g = gcd(x,y)
        prior = (1,1) if replace else (x//g,y//g)
        continuation = 1 if h==1 else max(cell.pair(e,m,h-1,prior))
        value += F(x+y,2*D)*continuation
    return value


def compare(q,h):
    cell = Planner(6,(q,))
    skip,buy = cell.pair(3,8,h)
    paid = RULES[3:]
    values = {}
    winners = {}
    flags = []
    for read in ("none","hit","all"):
        scores = [remaining(cell,rule,read,h) for rule in paid]
        values[read] = max(scores)
        winners[read] = paid[scores.index(values[read])]
    for label in ("constant","prefer0","prefer1"):
        rule = targeted(label)
        values[label+"_hit"] = remaining(cell,rule,"hit",h)
        values[label+"_erased"] = remaining(cell,rule,"none",h)
        values[label+"_replaced"] = remaining(cell,rule,"all",h,True)
        values[label+"_share"] = filtered(cell,label)[1]
    if not values["none"] <= values["hit"] <= values["all"] == buy:
        flags.append("information")
    if max(remaining(cell,rule,"none",h) for rule in RULES[:3])!=skip:
        flags.append("skip")
    if values["prefer0_share"]!=F(16+q,32):
        flags.append("selection")
    if q==14 and h==8 and values["prefer0_hit"]!=buy:
        flags.append("hit")
    data = dict(skip=skip,full=buy,**values)
    return dict(flags=flags,q=q,h=h,winners=winners,
                **{k:str(v) for k,v in data.items()},
                percent={k:float(v*100) for k,v in data.items()})


def readout():
    """Recount strict preference conflicts, ties and outcomes from prior studies."""
    def archive(name):
        return json.loads(Path(__file__).with_name(name+".json").read_text())
    out = {}
    for name in ("birth","venture"):
        study = archive(name)
        yes,no = [],[]
        for row in study["results"].values():
            if "records" not in row and "rows" not in row:
                continue
            for z in row.get("records",row.get("rows")):
                free,paid = map(F,z["deadline"])
                ordinary,test = map(F,z["mean"])
                if paid>free and test<ordinary:
                    yes.append(row["start"]+[z["h"]])
                if paid<free and test>ordinary:
                    no.append(row["start"]+[z["h"]])
        out[name] = dict(disagree=[len(yes),len(no)],survival_only=yes,mean_only=no)
    rows = study["results"]["h23"]
    out["live"] = {k:dict(percent=float(F(r["end"])*100),mean=float(F(r["mean"])),
                          curve=[float(F(p)*100) for p in r["live"]])
                   for k,r in rows["trials"].items()}
    out["misses"] = [r["start"] for r in study["results"].values()
                     if "smallest" in r and r["smallest"] is None]
    gate = archive("unknown")["audit"]
    out["opposed"] = len(gate["opposed"])
    out["joint"] = {k:[float(F(n)*100) for n in r["informed"]+[r["joint"],r["plugin"]]]
                    for k,r in gate["challenge"]["cases"].items()}
    out["flags"] = []
    return out
