"""Cross-check a near cancellation of equilibrium clock slopes at low response."""
import json
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import dressed as d, carrier as c, binding_review as r

NAME = "recurring-cosmos-binding-limit-run"
RECIPE = d.u.ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {**d.SOURCES, "limit_grid":sha(RECIPE),
           **{k:sha(r.HERE/k) for k in ("binding_limit.md","binding_limit.py","test_binding_limit.py",
                                       "binding_review_results.json")}}
PAIR = d.SHAPES["both"]


def frequencies(length,load,b,tol):
    s,w,err = d.prepare(PAIR,0.,load,length,48,b,tol)
    if d.initial_error(s,PAIR)>1.e-6:
        raise ArithmeticError("background preparation changed charge")
    return w


def terms(a,length,load,n,tol):
    s,w,err = d.prepare(a,0.,load,length,n,0.,tol)
    E = sum(d.background(s,0.))
    h = s.phi
    g = (c.SPEED*c.motion.derivative(h,1/n))**2/(2*s.kappa)
    source = d.source(s)
    density = np.sum(abs(s.z[:len(a),:,0])**2,axis=1)
    pressure = float(np.dot(w,density)-(1+h[0])*source[0]+g[0]-(c.OMEGA*h[0])**2/(2*s.kappa))
    D = float(2*g.sum()/n-length*pressure)
    return dict(E=E,D=D,w=w.tolist(),charge=d.initial_error(s,a),residual=err,
                closure=float(source.sum()/n-E-D))


def decision(values,floor):
    limit = 4*max(floor,max(values)-min(values),1.e-13)
    return 1 if min(values)>limit else -1 if max(values)<-limit else 0


def trial(key):
    L,level,name = key.split("_")
    length,load = int(L),float(level)
    n,h,tol = (96,.002,1.e-10) if name=="fine" else (48,.004,1.e-8)
    def ratio(b):
        x,y = frequencies(length,load,b,tol)
        return float(np.log(y/x))
    def central(fun):
        x = (fun(h)-fun(-h))/(2*h)
        y = (fun(h/2)-fun(-h/2))/h
        return [x,y,(4*y-x)/3]
    background = central(ratio)
    if not load:
        return dict(background=background)
    calls = []
    def evaluate(a):
        row = terms(a,length,load,n,tol)
        calls.append(row)
        return row
    joint = evaluate(PAIR)
    weight = []
    for a in PAIR:
        p = evaluate((a,))
        weight.append(p["D"]/p["E"])
    def change(j):
        def at(dq):
            a = list(PAIR)
            a[j] += dq/4
            return evaluate(tuple(a))["D"]/joint["w"][j]
        return central(at)
    left,right = [change(i) for i in range(2)]
    return dict(background=background,charge_route=[y-x for x,y in zip(left,right)],left=left,right=right,
                weight=weight[0]-weight[1],closure=max(abs(p["closure"]) for p in calls),
                charge=max(p["charge"] for p in calls),residual=max(p["residual"] for p in calls))


def summary():
    jobs,inputs = collect(NAME,GRID,lambda x:x["sources"]==SOURCES)
    data = {k:jobs[k,]["row"] for k in GRID["part"]}
    review = json.loads((r.HERE/"binding_review_results.json").read_bytes())
    flags = [k for k,x in data.items() if "lost" in x or x.get("closure",0.)>1.e-6 or x.get("charge",0.)>1.e-6]
    overview = {}
    for key in data:
        L,level,name = key.split("_")
        if name!="fine" or level=="0":
            continue
        required = [f"{L}_{z}_{a}" for z in (level,"0") for a in ("fine","coarse")]
        if any(k in flags for k in required):
            continue
        f,g,f0,g0 = (data[k] for k in required)
        floor = max(abs(x["background"][-1]) for x in (f0,g0))
        v = [x[k][-1] for x in (f,g) for k in ("background","charge_route")]
        linear = float(level)*review["weak"][L]["linear"]["colocated"]
        overview.setdefault(L,{})[level] = dict(clock=decision(v,floor),estimates=v,
            spread=max(v)-min(v),floor=floor,linear=linear,weight=f["weight"],
            weight_sign=decision([f["weight"],g["weight"]],0.),weight_change=abs(f["weight"]-g["weight"]))
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_binding_limit"))
    if not tests.wasSuccessful():
        flags.append("tests")
    return dict(tests=tests.testsRun,flags=flags,sources=SOURCES,inputs=inputs,rows=data,overview=overview)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        try:
            row = trial(key)
        except ArithmeticError as exc:
            row = dict(lost=str(exc))
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=row))
        verdict("diagnostic")
    else:
        results = summary()
        evidence("summary",results)
        verdict("gap" if results["flags"] else "diagnostic")
