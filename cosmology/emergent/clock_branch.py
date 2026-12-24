"""Fixed eighth-order path versus independently located zeros."""
from scipy.optimize import brentq
import json
from rip_queue.data import sha
from . import scheduled,clock_directions as d

INPUT = scheduled.AREA/"clock_directions_results.json"


def prediction():
    ref = json.loads(INPUT.read_bytes())["panels"]["refined_384"]["0.02"]
    r = ref["derived"]["slope"]
    A = ref["J"]/r**2
    c = ref["derived"]["c6"]
    return r,A,c,-c/(2*r*(r*r-1)*A)


def trial(key):
    L,k = key.split("_")
    k = float(k)
    r,A,c,alpha = prediction()
    forecast = r+alpha*k*k
    def compute(n):
        g = d.m.p.Grid(int(L),n)
        s = g.solve((.6,d.root()),0.)
        def response(u):
            return d.direct(g,s,1,k,k*u)-d.direct(g,s,0,k,k*u)
        straight,adjusted = response(r),response(forecast)
        root = brentq(response,.12,.38,xtol=1.e-13)
        return dict(r=r,k=k,predicted=forecast,straight=straight,adjusted=adjusted,
                    root=root,inferred=(root-r)/(k*k),root_gap=root-forecast,root_delta=response(root))
    return dict(fine=compute(224),coarse=compute(160))


def reduce(rows,flags):
    out = {}
    for key,v in rows.items():
        if "lost" in v:
            continue
        L,k = key.split("_")
        a,b = v["coarse"],v["fine"]
        change = abs(a["adjusted"]-b["adjusted"])
        out.setdefault(L,{})[k] = dict(**b,change=change,root_change=abs(a["root"]-b["root"]),
            resolved=abs(b["adjusted"])>4*max(change,1.e-13))
    for group in out.values():
        for z in group.values():
            for small in group.values():
                if z["k"]==2*small["k"] and small["resolved"] and z["resolved"]:
                    z["suppression"] = z["adjusted"]/small["adjusted"]
    return dict(panels=out,prediction=prediction())


if __name__=="__main__":
    scheduled.study("clock-branch","clock_branch",{**d.m.f.SOURCES,"first":sha(INPUT),
        **{k:sha(scheduled.AREA/k) for k in ("clock_directions.py","moment_response.py")}},trial,reduce)
