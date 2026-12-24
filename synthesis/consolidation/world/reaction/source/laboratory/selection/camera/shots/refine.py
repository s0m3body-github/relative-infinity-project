"""Isolate aliasing in the delayed signal with frozen zero-delay populations."""
from itertools import product
import json
from math import pi
import sys
import unittest
import numpy as np
from scipy.stats import ncf
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import windows as w

OLD = json.loads((w.t.HERE/"windows_results.json").read_bytes())
assert OLD["sources"]==w.SOURCES
FILES = ("refine.py","test_refine.py","refine.md","windows_results.json")
SOURCES = w.SOURCES|{name:sha(w.t.HERE/name) for name in FILES}
GRIDS = {"base":(32,192,64),"next":(64,192,64),"fine":(128,384,128)}
GRID = dict(part=["tests",*(f"{n}_{width}_{grid}" for n,width,grid in
                         product(w.t.DELAYS,w.p.WIDTHS,GRIDS))])


def source(width,density,steps):
    end = int(max(16,8*width))
    v = np.linspace(-end,end,end*density+1)
    def transfer(t,area):
        a,b = w.p.pulse.pulse(v*.001,area,t,steps)
        return abs(b)**2/(abs(a)**2+abs(b)**2)
    s = np.exp(-.5*(v/width)**2)*transfer(300,pi)
    s[[0,-1]] *= .5
    return v,s/s.sum(),transfer(30,pi/2),transfer(60,pi)


def run(k):
    if k=="tests":
        group = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_refine")
        tests = unittest.TextTestRunner().run(group)
        return dict(ok=tests.wasSuccessful(),tests=tests.testsRun)
    order,width,grid = k.split("_")
    density,steps,cells = GRIDS[grid]
    src = source(float(width),density,steps)
    return [w.components(src,int(order),j,cells) for j in range(len(w.p.CUTS))]


def ports(old,amplitude):
    d = old["mean"]
    return np.array([d,1-d])*amplitude/old["peak"]


def union(noncentral):
    ratio = w.FAR["ratio"]
    k = len(noncentral)
    tails = 1.-ncf.cdf(ratio,19,19,noncentral)
    assert np.all((tails>=0)&(tails<=1))
    return min(1.,float((k-1)*sum(tails)))


def bound(row,terms,total,factor):
    r = [(z+row["mean"]*a)/(total-a) for z,a in terms["wings"]]
    return union(20*(np.array(r)*factor/.020)**2)


def evaluate():
    data,digests = collect("world-trial-refine-run",GRID,lambda q:q["sources"]==SOURCES)
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] else ["tests"]
    history = {}
    for grid in GRIDS:
        results = {}
        for label,orders in OLD["settings"].items():
            _,width,j,_,_ = label.split("/")
            result = {}
            for n,previous in orders.items():
                m = data[f"{n}_{width}_{grid}",]["row"][int(j)]
                x = ports(previous,m["amplitude"])
                row = w.score(int(n),m,x)
                if n=="60":
                    row["pair_equal"] = bound(row,m,x.sum(),1.)
                    row["pair_adjusted"] = bound(row,m,x.sum(),max(row["high"],1./row["low"]))
                    row["best_adjusted"] = min(row["pair_adjusted"],row["wing_adjusted"])
                result[n] = row
            results[label] = result
        history[grid] = results
    new = w.combine(history["fine"],history["next"])
    base = w.combine(history["next"],history["base"])
    check = {}
    for mode,sets in new.items():
        check[mode] = {}
        for n,q in sets["orders"].items():
            change = q["refine"]
            if change["off"]>.005 or change["lower"]>.01 or change.get("best_adjusted",0.)>.0001:
                flags.append(mode+"/"+n)
            check[mode][n] = {k:max(abs(v[n][k]-OLD["settings"][key][n][k])
                                for key,v in history["fine"].items() if key.endswith("/"+mode))
                                for k in ("off","lower","adjusted","peak")}
    return dict(inputs=digests,sources=SOURCES,flags=flags,tests=tests,grids=GRIDS,results=new,
                previous=base,against_archived=check,settings=history["fine"])


if __name__=="__main__":
    if len(sys.argv)>1:
        k = sys.argv[1]
        z = run(k)
        evidence("reading",dict(parameters=dict(part=k),sources=SOURCES,row=z))
        verdict("diagnostic" if k!="tests" or z["ok"] else "gap")
    else:
        z = evaluate()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
