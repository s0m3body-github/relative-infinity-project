"""Bound the measured range and far-delay contamination after a finite camera."""
from itertools import product
import json
from math import exp,expm1
import unittest

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from .. import record as cam
from . import bounds as b
from . import trials as t

p = cam.p
OLD = json.loads((p.HERE/"paths_results.json").read_bytes())
FAR = json.loads((t.HERE/"refit_results.json").read_bytes())["far"]["60"]
FILES = ("windows.py","test_windows.py","windows.md","refit_results.json")
SOURCES = b.SOURCES|{name:sha(t.HERE/name) for name in FILES}
assert OLD["sources"]==cam.SOURCES


def envelope(v,z,g,n,cells):
    grey,red = t.DELAYS[n]
    u = b.phase(n,1.)*v
    theta = max(abs(red-c) for c in b.CENTRES)
    lower = 2*z.sum()-theta**2*(abs(z)@(u*u))
    total = min(float(abs(g).sum()),abs(g.sum())+theta*(abs(g)@abs(u)))
    def off(time):
        a,bend = min(b.CENTRES),max(b.CENTRES)
        delta = time-np.linspace(a,bend,cells+1)
        waves = np.exp(1j*delta[:,None]*u)
        def upper(y):
            return float(max(abs(waves@y))+((bend-a)/cells)**2/8*(abs(y)@(u*u)))
        return upper(z),upper(g)
    slow,both = off(grey)
    wings = [off(time) for time in FAR["delays"]] if n==60 else []
    return dict(lower=float(lower),total=float(total),off_slow=slow,off_total=both,wings=wings)


def components(src,n,j,cells):
    v,s,h,q = src
    w,blur = p.CUTS[j]
    sl,sh = p.camera(v*p.TE,w,blur)
    fl,fh = p.camera(v*p.TE+6.,w,blur)
    m = s*q**(n-1)*2*h*(1-h)
    z = m*(sl-fl)
    g = z+m*(sh-fh)
    assert abs(g.sum())<1.e-10
    return envelope(v,z,g,n,cells)|dict(amplitude=float(2*z.sum()))


def gain(observed,original):
    return observed/(1-observed)*(1-original)/original


def score(n,m,direct):
    total = sum(direct)
    d = direct[0]/total
    lower = max(0.,(m["lower"]-2*d*m["total"])/total)
    g = m["total"]/total
    def radius(z,a):
        return (z+d*a)/(total-a)
    delta = radius(m["off_slow"],m["off_total"])
    assert 0<d-delta<=d+delta<1 and g<1
    key = str(n)
    _,red = b.SHOTS["shots"][key]
    summary = b.SHOTS["summary"][key]
    lo,hi = summary["grey"]["mean_interval"]
    low,high = gain(lo,d+delta),gain(hi,d-delta)
    k = max(high,1/low)
    def bound(factor):
        return b.chance(len(red["p"]),lower,g,summary["red"]["range"]+.0001,factor)
    out = dict(mean=d,off=delta,low=low,high=high,lower=lower,modulation=g,
               equal=bound(1.),adjusted=bound(k),peak=m["amplitude"]/total)
    if n==60:
        r2 = sum(radius(*v)**2 for v in m["wings"])
        for name,f in (("wing_equal",1.),("wing_adjusted",k)):
            out[name] = FAR["tail"]+(1-FAR["tail"])*(-expm1(-10*r2*(f/.020)**2))
    return {key:float(v) for key,v in out.items()}


def band(rows,field):
    v = [r[field] for r in rows]
    return [min(v),max(v)]


def combine(high,low):
    groups = {}
    for mode in ("silent","missed","both"):
        a = {name:q for name,q in high.items() if name.endswith("/"+mode)}
        counts = {}
        for n in t.DELAYS:
            key = str(n)
            label = f"{n}/{mode}"
            rows = {name:r[key] for name,r in a.items()}
            bands = {k:band(rows.values(),k) for k in next(iter(rows.values()))}
            assert np.allclose(bands["peak"],OLD["results"][label]["contrast"],rtol=0.,atol=1.e-10)
            def worst(q):
                return max(rows,key=lambda name:rows[name][q])
            changed = {k:max(abs(q[k]-low[name][key][k]) for name,q in rows.items())
                       for k in bands}
            counts[key] = dict(bands=bands,refine=changed,example=rows["1000/2.0/4/75/"+mode],
                               largest_gain_bound=worst("adjusted"),
                               balanced=sum(r["low"]<=1<=r["high"] for r in rows.values()))
        accepted = {}
        for name,group in a.items():
            shared = common_gain(group)
            if shared[0]<=shared[1]:
                accepted[name] = shared
        groups[mode] = dict(orders=counts,common_gain=accepted,settings=len(a))
    return groups


def common_gain(group):
    return [max(r["low"] for r in group.values()),min(r["high"] for r in group.values())]


def evaluate():
    group = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_windows")
    tests = unittest.TextTestRunner().run(group)
    flags = [] if tests.wasSuccessful() else ["tests"]
    data,ids = collect("world-camera-paths-run",cam.GRID,lambda r:r["sources"]==cam.SOURCES)
    assert ids==OLD["inputs"]
    by_grid = {}
    for res in p.RES:
        cells = 16 if res=="lo" else 32
        grid = {}
        for w in p.WIDTHS:
            src = p.source(w,res)
            for n in t.DELAYS:
                for j in range(len(p.CUTS)):
                    m = components(src,n,j,cells)
                    for spacing,L in product(p.DT,p.LIFE):
                        dt = 1000 if n==2 else spacing
                        trials = [data[f"{n}_{dt}_{w}_{res}_{i}",]["row"] for i in cam.REPEATS]
                        pkt = cam.parts(trials,j,L)
                        assert abs(m["amplitude"]*exp(-(n-1)/L)-pkt["signal"])<1.e-10
                        for mode in ("silent","missed","both"):
                            port = cam.ports(pkt,mode).mean(axis=0)*exp((n-1)/L)
                            name = f"{spacing}/{w}/{j}/{L}/{mode}"
                            grid.setdefault(name,{})[str(n)] = score(n,m,port)
        by_grid[res] = grid
    a = combine(by_grid["hi"],by_grid["lo"])
    for mode,values in a.items():
        for key,z in values["orders"].items():
            if z["refine"]["lower"]>.01 or z["refine"]["off"]>.005:
                flags.append(mode+"/"+key)
    return dict(inputs=ids,sources=SOURCES,history=cam.SOURCES,tests=tests.testsRun,
                flags=flags,results=a,settings=by_grid["hi"])


if __name__=="__main__":
    z = evaluate()
    evidence("summary",z)
    verdict("gap" if z["flags"] else "diagnostic")
