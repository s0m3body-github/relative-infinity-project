"""Velocity reversal, conditional independence and continuous emission windows."""
from math import exp,log
import json
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from ... import count
from . import ladder as l
from . import returning as r

HERE = l.HERE
OLD = json.loads((HERE/"return_results.json").read_bytes())
SOURCES = {k:sha(HERE/k) for k in ("association.py","test_association.py","association.md","return_results.json")}
assert r.SOURCES==OLD["sources"]
CONTROLS = {"reference":("16","60","90"),"all":("16","30","60","90")}
RULES = ("static","independent","normal","arbitrary")


def odd(w,x):
    end = np.clip(np.cumsum(w),0.,1.)
    end[-1] = 1.
    edges = np.unique(np.r_[0.,end,1-end])
    u = (edges[:-1]+edges[1:])/2
    delta = x[np.searchsorted(end,u)]-x[np.searchsorted(end,1-u)]
    return float(np.diff(edges)@(delta*delta))*.25


def window(k,u,v,band):
    a,b = band
    if v<=a:
        return None
    low = max(55.,k/log(v/a))
    high = min(95.,k/log(u/b)) if u>b else 95.
    return None if low>high else [low,high]


def evaluate(matrix,width):
    vel,s,q,ar,ai,br,bi,cr,ci,*survival = matrix.T
    assert np.all(np.diff(vel)>0)
    _,dt,_,_ = l.ports(ar+1j*ai,br+1j*bi,cr+1j*ci)
    w = s*q*dt*np.exp(-.5*(vel/width)**2)*np.gradient(vel)
    w /= w.sum()
    out = {}
    for n,stay in zip(count.ORDERS[1:],survival):
        x = stay*q**(n//2-1)
        m = r.moments(w,x)
        loss = odd(w,x)
        bound = max(m["independent"]-loss,m["reverse"])
        out[str(n)] = m|dict(odd=loss,normal_min=bound,normal_count=bound*exp(-(n-2)/75))
    return out


def band(n,method):
    def edges(k):
        p = r.POINTS[k]["count"]
        e = 0. if method=="bars" else .005
        return [2*p["low"]-(1+e)*p["value"],2*p["high"]-(1-e)*p["value"]]
    a,b = edges(n)
    if method=="floating":
        lo,hi = edges("2")
        return [a/hi,b/lo]
    return [a,b]


def limits(entry,method,orders,rule):
    scope = []
    for n in orders:
        m = entry[n]
        lo = m[dict(static="same",independent="independent",normal="normal_min",arbitrary="reverse")[rule]]
        hi = lo if rule in ("static","independent") else m["same"]
        scope.append(window(int(n)-2,lo,hi,band(n,method)))
    return r.intersect(scope)


def score():
    tests = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromName(__package__+".test_association"))
    flags = [] if tests.wasSuccessful() else ["tests"]
    data,digests = collect("world-ladder-run",l.GRID,lambda z:z["sources"]==OLD["history"])
    assert digests==OLD["inputs"]
    rows = {k:x["row"] for (k,),x in data.items()}
    scans = {}
    original = 0.
    for mode in l.MODES:
        for res in ("lo","hi"):
            a = np.concatenate([np.array(rows[f"{mode}_{res}_{i}"]["matrix"]) for i in range(l.CHUNKS)])
            assert np.array_equal(a[:,0],l.velocities(res))
            for w in count.WIDTHS:
                key = f"{mode}/{w}"
                p = evaluate(a,w)
                scans.setdefault(key,{})[res] = p
                if res=="hi":
                    for n,t in OLD["moments"][key].items():
                        original = max(original,max(abs(p[n][k]-t[k]) for k in t))
    if original>1.e-11:
        flags.append("original")
    change = {term:max(abs(x["lo"][n][term]-x["hi"][n][term]) for x in scans.values()
                         for n in CONTROLS["all"]) for term in ("odd","normal_count","reverse")}
    if max(change.values())>.001:
        flags.append("resolution")
    summary = {}
    for method in ("bars","wider","floating"):
        for name,orders in CONTROLS.items():
            for rule in RULES:
                intervals = {k:limits(x["hi"],method,orders,rule) for k,x in scans.items()}
                valid = {k:v for k,v in intervals.items() if v}
                peak = max(valid,key=lambda k:valid[k][1]) if valid else None
                summary[f"{method}/{name}/{rule}"] = dict(
                    central=[k for k,(a,b) in valid.items() if a<=75<=b],
                    one_error=[k for k,(a,b) in valid.items() if a<=85 and b>=65],
                    maximum=valid[peak][1] if peak else None,example=peak,windows=valid)
    minimum,key = min((v["hi"]["90"]["normal_count"],k) for k,v in scans.items())
    return dict(inputs=digests,sources=SOURCES,history=OLD["history"],flags=flags,tests=tests.testsRun,
                replay=original,change=change,summary=summary,details=scans,
                minimum_90_at_75=minimum,minimum_setting=key,
                maximum_odd_90=max(v["hi"]["90"]["odd"] for v in scans.values()))


if __name__=="__main__":
    z = score()
    evidence("summary",z)
    verdict("gap" if z["flags"] else "diagnostic")
