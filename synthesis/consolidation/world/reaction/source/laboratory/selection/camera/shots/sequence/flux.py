"""Direct reconstruction of the modulated difference conditional on the measured sum."""
from itertools import product
from math import pi
import json
import sys
import unittest

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import ports as p

HERE = p.HERE
FILES = ("ports_results.json","test_sum.py","flux.md","flux.py")
SOURCES = p.SOURCES|{name:sha(HERE/name) for name in FILES}
PRIOR = json.loads((HERE/"ports_results.json").read_bytes())
assert PRIOR["sources"]==p.SOURCES and not PRIOR["flags"]
BLUE = PRIOR["results"]["free"]["fits"]["joint"]["primary"]["blue"]
RED = p.OLD["profiles"]["free_0"]["fitted"][:6]
CAL = ("blue","plot","red")
KINDS = ("signed","positive")
PERIOD = {"1.4":1.4,"1.5":1.5,"1.6":1.6,**{k:PRIOR["results"][k]["fits"]["joint"]["primary"]["model"][1]
                                   for k in ("nominal0","nominal35")}}
GRID = dict(part=["tests",*["_".join(t) for t in product(CAL,CAL,KINDS,("4","8"))]])


def samples(j,cal,zero):
    records = p.data()[2*j:2*j+2]
    models = dict(blue=BLUE,plot=[0.,1.,0.]*2,red=RED)
    out = []
    for i,(x,y) in enumerate(records):
        start = i*3
        base,height = models[cal][start:start+2]
        out.append((x-models[zero][start+2],(y-base)/height))
    return (*out,models[cal][1]/models[cal][4])


def rule(knots,order):
    z,w = np.polynomial.legendre.leggauss(order)
    r = np.diff(knots)[:,None]/2
    return (knots[:-1,None]+r*(1+z)).ravel(),(w*r).ravel()


def extra(c,vis):
    if c>=PRIOR["lower95"]:
        return 0.
    if vis<PRIOR["lower95"]:
        return None
    return float((PRIOR["lower95"]-c)/(vis-c))


def project(x,w,s,d,period,gain,kind):
    env = s if kind=="signed" else np.maximum(s,0.)
    phase = x*2*pi/period
    a = env[:,None]*np.column_stack((np.cos(phase),np.sin(phase)))
    def solve(mask):
        z = np.sqrt(w[mask])
        return np.linalg.lstsq(a[mask]*z[:,None],d[mask]*z,rcond=None)[0]
    ab = solve(slice(None))
    # All quadrature rules include the strip boundaries as nodes of the partition.
    radius = w.sum()/2
    folds = np.clip(np.floor((x+radius)*4/radius).astype(int),0,7)
    pred = np.empty_like(d)
    for i in range(8):
        mask = folds==i
        pred[mask] = a[mask]@solve(~mask)
    local = np.linalg.norm(ab)
    integrated = local*np.linalg.norm(w@a)/(w@env)
    actual = float((w@d)/(w@s))
    fitted = float((w@a)@ab/(w@env))
    physical = bool(local<=1. and np.min(env)>=0.)
    c = p.span(integrated,gain)
    def rms(y):
        return float(np.sqrt((w@(y*y))/w.sum()))
    return dict(local=float(local),ab=ab.tolist(),visibility=float(integrated),calibrated=float(c),
                observed=actual,fitted=fitted,residual=fitted-actual,held=rms(pred-d),smooth=rms(d),
                negative=float((w@np.maximum(0.,-s))/(w@abs(s))),physical=physical,
                tail=p.extreme(c),extra=extra(integrated,local) if physical else None)


def integrate(j,cal,zero,kind,radius,order):
    a,b,gain = samples(j,cal,zero)
    assert max(a[0][0],b[0][0])<=-radius and min(a[0][-1],b[0][-1])>=radius
    bounds = np.linspace(-radius,radius,9)
    knots = np.unique(np.clip(np.r_[a[0],b[0],bounds],-radius,radius))
    s = np.interp(knots,*a)+np.interp(knots,*b)
    k = np.flatnonzero(s[:-1]*s[1:]<0.)
    zeros = knots[k]-s[k]*np.diff(knots)[k]/np.diff(s)[k]
    x,w = rule(np.unique(np.r_[knots,zeros]),order)
    u,v = np.interp(x,*a),np.interp(x,*b)
    return {key:project(x,w,(u+v)/2,(u-v)/2,wavelength,gain,kind)
            for key,wavelength in PERIOD.items()}


def run(k):
    if k=="tests":
        group = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_sum")
        tests = unittest.TextTestRunner().run(group)
        return dict(ok=tests.wasSuccessful(),tests=tests.testsRun)
    cal,zero,kind,grid = k.split("_")
    return {f"{colour}/{r}":integrate(j,cal,zero,kind,r,int(grid))
              for j,colour in enumerate(("red","blue")) for r in (.75,1.,1.5,1.75)}


def compare():
    data,digests = collect("world-trial-flux-run",GRID,lambda q:q["sources"]==SOURCES)
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] else ["tests"]
    results = {}
    change = {k:0. for k in ("visibility","held","local","observed")}
    for tags in product(CAL,CAL,KINDS):
        label = "_".join(tags)
        lo,hi = [data[label+"_"+res,]["row"] for res in ("4","8")]
        for group,entries in hi.items():
            for wave,v in entries.items():
                for k,old in change.items():
                    change[k] = max(old,abs(v[k]-lo[group][wave][k]))
        results[label] = hi
    if change["visibility"]>.00001 or change["held"]>.0001:
        flags.append("refine")
    return dict(inputs=digests,sources=SOURCES,flags=flags,tests=tests,refinement=change,period=PERIOD,results=results)


if __name__=="__main__":
    if len(sys.argv)>1:
        k = sys.argv[1]
        z = run(k)
        evidence("reading",dict(parameters=dict(part=k),sources=SOURCES,row=z))
        verdict("gap" if not z.get("ok",True) else "diagnostic")
    else:
        z = compare()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
