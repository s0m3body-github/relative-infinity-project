"""Separate the repeated selection into mean transmission and its covariance."""
from math import exp
import json
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from ... import count
from . import ladder as l

ARCHIVE = json.loads((l.HERE/"ladder_results.json").read_bytes())
POINTS = ARCHIVE["observations"]
SOURCES = {k:sha(l.HERE/k) for k in ("return.md","returning.py","test_return.py","ladder_results.json")}


def moments(w,x):
    order = np.argsort(x)
    w,x = w[order],x[order]
    mean = float(w@x)
    same = float(w@(x*x))
    variance = float(w@((x-mean)**2))
    ends = np.clip(np.cumsum(w),0.,1.)
    ends[-1] = 1.
    edges = np.unique(np.r_[0.,ends,1-ends])
    u = (edges[1:]+edges[:-1])/2
    terms = x[np.searchsorted(ends,u)]*x[np.searchsorted(ends,1-u)]
    minimum = float(np.diff(edges)@terms)
    assert minimum<=mean**2+1.e-12 and abs(same-variance-mean**2)<1.e-12
    return dict(mean=mean,variance=variance,reverse=minimum,independent=mean**2,same=same)


def allowed(lo,hi,a,b):
    if lo>b or hi<a:
        return None
    if hi==lo:
        return [0.,1.]
    return [max(0.,(a-lo)/(hi-lo)),min(1.,(b-lo)/(hi-lo))]


def intersect(ranges):
    if None in ranges:
        return None
    lwr,upr = max(a for a,b in ranges),min(b for a,b in ranges)
    return [lwr,upr] if lwr<=upr else None


def weighted(matrix,width):
    v,s,q,ar,ai,br,bi,cr,ci,*survival = matrix.T
    _,dt,_,_ = l.ports(ar+1j*ai,br+1j*bi,cr+1j*ci)
    dv = np.diff(v)
    w = s*np.exp(-.5*(v/width)**2)*q*dt*.5*(np.r_[dv,0.]+np.r_[0.,dv])
    w /= w.sum()
    return {str(n):moments(w,q**(n//2-1)*stay) for n,stay in zip(count.ORDERS[1:],survival)}


def assess(table,life,extra):
    rows = {}
    for k,t in table.items():
        obs = POINTS[k]["count"]
        a = 2*obs["low"]-(1+extra)*obs["value"]
        b = 2*obs["high"]-(1-extra)*obs["value"]
        keep = exp(-(int(k)-2)/life)
        u,y,z = [keep*t[j] for j in ("reverse","independent","same")]
        rows[k] = dict(opposite=u,independent=y,repeated=z,covariance=z-y,band=[a,b],
                       independent_pull=count.compare(y,obs)["pull"],excess=u-b,
                       rho=allowed(y,z,a,b),any_coupling=u<=b and z>=a)
    train = intersect([rows[k]["rho"] for k in ("16","30","60")])
    joint = intersect([train,rows["90"]["rho"]])
    at90 = rows["90"]
    forecast = None if train is None else [
        at90["independent"]+x*at90["covariance"] for x in train]
    return dict(orders=rows,first_three=train,forecast=forecast,all_four=joint,
                independent_all=all(r["band"][0]<=r["independent"]<=r["band"][1] for r in rows.values()),
                free_all=all(r["any_coupling"] for r in rows.values()))


def score():
    tests = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromName(__package__+".test_return"))
    flags = [] if tests.wasSuccessful() else ["tests"]
    assert {k:v for k,v in l.SOURCES.items() if k!="test_ladder.py"}=={
        k:v for k,v in ARCHIVE["sources"].items() if k!="test_ladder.py"}
    data,digests = collect("world-ladder-run",l.GRID,lambda r:r["sources"]==ARCHIVE["sources"])
    assert digests==ARCHIVE["inputs"]
    rows = {k:r["row"] for (k,),r in data.items()}
    ratios,cases = {},{}
    diff = 0.
    for mode in l.MODES:
        matrix = np.concatenate([np.array(rows[f"{mode}_hi_{i}"]["matrix"]) for i in range(l.CHUNKS)])
        assert np.array_equal(matrix[:,0],l.velocities("hi"))
        for width in count.WIDTHS:
            k = f"{mode}/{width}"
            ratios[k] = weighted(matrix,width)
            old = ARCHIVE["readings"][f"{mode}/hi/{width}"]["orders"]
            for life in (55,75,95):
                for label,margin in (("bars",0.),("wider",.005)):
                    key = f"{label}/{k}/{life}"
                    q = assess(ratios[k],life,margin)
                    cases[key] = q
                    for n,t in q["orders"].items():
                        diff = max(diff,abs(t["repeated"]-old[n]["count"][str(life)]["predicted"]))
    if diff>1.e-11:
        flags.append("original count")
    stats = {}
    for label in ("bars","wider"):
        for life in (55,75,95):
            samples = {k:q for k,q in cases.items() if k.startswith(label+"/") and k.endswith("/"+str(life))}
            stats[f"{label}/{life}"] = {key:[k for k,q in samples.items() if q[key]]
                for key in ("first_three","all_four","independent_all","free_all")}
    return dict(inputs=digests,sources=SOURCES,history=ARCHIVE["sources"],flags=flags,
                tests=tests.testsRun,replay_maximum=diff,moments=ratios,results=cases,summary=stats)


if __name__=="__main__":
    z = score()
    evidence("summary",z)
    verdict("gap" if z["flags"] else "diagnostic")
