"""Independent calibration by total energy and tests along that energy contour."""
import json
import sys
import unittest
from . import cancellation as p, binding_limit as s
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

INFERRED = .003741800
NAME = "recurring-cosmos-composition-run"
RECIPE = p.r.ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {**p.SOURCES,**s.SOURCES,"composition_grid":sha(RECIPE),
           **{k:sha(p.r.HERE/k) for k in ("composition.md","composition.py","test_composition.py")}}
SHAPES = (.40,.45,.50,.55,.58,.59,.599,.60,.601,.61,.62,.65,.70,.75,.80,.85)
LOADS = {"forecast":p.AT,"inferred":INFERRED,"old":.5,"zero":0.}


def match(g,a,load,reference):
    def residual(x):
        return g.solve((a,x),load).energy-reference.energy
    other = float(p.brentq(residual,.35,1.32,xtol=1.e-14))
    v = g.solve((a,other),load)
    pressure = float(2*np.dot(v.w-1-v.h[-1],v.A[:,-1]**2)+np.sum(v.A[:,-1]**4))
    if load:
        pressure -= v.h[-1]**2/(2*load)
    # h'' = mu^2(h+load*S), h'(0)=0.
    grad = g.mu**2*(g.I@(v.h+2*load*(v.A*v.A-v.B*v.B).sum(axis=0)))
    twice_G = float(2*g.W@(grad*grad)/(load*g.mu**2)) if load else 0.
    return dict(other=other,dE=v.energy-reference.energy,D=v.D,delta=v.D-reference.D,
                twice_G=twice_G,boundary=g.length*pressure,closure=twice_G-g.length*pressure-v.D,
                w=v.w.tolist(),slope=v.response.tolist(),C=v.contrast,tangent=-float(v.w[0])*v.contrast)


def independent(length,load,n):
    h,tol = (.001,1.e-11) if n==192 else (.002,1.e-10)
    def derivative(f):
        coarse = (f(h)-f(-h))/(2*h)
        fine = (f(h/2)-f(-h/2))/h
        return float((4*fine-coarse)/3)
    def ratio(b):
        x,y = s.frequencies(length,load,b,tol)
        return np.log(y/x)
    direct = derivative(ratio)
    if not load:
        return dict(direct=direct)
    def evaluate(a):
        return s.terms(a,length,load,n,tol)
    base = evaluate(p.BASE)
    def vary(i):
        def measured(dq):
            a = list(p.BASE)
            a[i] += dq/4
            return evaluate(tuple(a))["D"]/base["w"][i]
        return derivative(measured)
    t = [evaluate((a,)) for a in p.BASE]
    return dict(direct=direct,charge=vary(1)-vary(0),G=t[0]["D"]/t[0]["E"]-t[1]["D"]/t[1]["E"])


def trial(key):
    kind,L,k,n = key.split("_")
    if kind=="check":
        return independent(int(L),float(k),int(n))
    g = p.Grid(int(L),int(n))
    load = LOADS[k]
    ref = g.solve(p.BASE,load)
    return dict(E=ref.energy,D=ref.D,items={str(a):match(g,a,load,ref) for a in SHAPES})


def summary():
    jobs,inputs = collect(NAME,GRID,lambda x:x["sources"]==SOURCES)
    data = {k:jobs[k,]["row"] for k in GRID["part"]}
    flags = [k for k,x in data.items() if "lost" in x]
    reports,checks = {},{}
    for key,v in data.items():
        kind,L,k,n = key.split("_")
        if "lost" in v:
            continue
        if kind=="check":
            if n=="192":
                checks[k]=v
            continue
        if n!="160":
            continue
        earlier = data[f"{kind}_{L}_{k}_112"]
        if "lost" in earlier:
            continue
        def error(a):
            r = v["items"][a]
            return max(abs(earlier["items"][a]["delta"]-r["delta"]),abs(r["dE"]),1.e-12)
        items = v["items"]
        worst = max(items,key=lambda a:abs(items[a]["delta"]))
        found = [a for a in items if abs(items[a]["delta"])>4*error(a)]
        if (max(abs(y["dE"]) for y in items.values())>1.e-10 or
            max(abs(y["closure"]) for y in items.values())>1.e-9 or
            ("0.85" in found) or (k=="zero" and found)):
            flags.append(key)
        reports[L+"_"+k] = dict(E=v["E"],D=v["D"],largest=worst,change=items[worst]["delta"],
            grid=error(worst),resolved=found,max_energy=max(abs(y["dE"]) for y in items.values()),
            tangent=items["0.6"]["tangent"],control=items["0.85"]["delta"])
    test = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_composition"))
    if not test.wasSuccessful():
        flags.append("tests")
    return dict(tests=test.testsRun,flags=flags,sources=SOURCES,inputs=inputs,rows=data,
        reports=reports,checks=checks,forecast_error=(p.AT/INFERRED-1),
        G_error=checks.get(str(p.AT),{}).get("G",p.FORECAST["predicted_G"])-p.FORECAST["predicted_G"]
        if str(p.AT) in checks else None)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        try:
            row = trial(key)
        except (ArithmeticError,ValueError) as exc:
            row = dict(lost=str(exc))
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=row))
        verdict("diagnostic")
    else:
        results = summary()
        evidence("summary",results)
        verdict("gap" if results["flags"] else "diagnostic")
