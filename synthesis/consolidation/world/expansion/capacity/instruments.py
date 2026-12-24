"""Cross the two independent frequency ratios with the same allocation rule."""
import json
from math import exp, fsum
import sys
import unittest
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import pair as p

NAME = "world-capacity-clocks-run"
RECIPE = p.ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {k:sha(p.HERE/k) for k in (
    "../rates_results.json","test_pair.py","pair.py","protocol.md","instruments.py")}
SOURCES["grid"] = sha(RECIPE)
DISTANCES = (0., .25, .5, .75, 1., 1.5, 2., 2.5, 3.5)


def reversal(direction, k):
    # A sign-changing interior root. The zero tail must never supply an endpoint.
    lo, hi = 0., 1.95/max(p.DIRECTIONS[direction])
    slope = lambda z:p.state("101",z,direction,k)["g"]
    if not slope(lo)<0<slope(hi):
        raise ArithmeticError("missing interior reversal")
    for _ in range(44):
        mid = (lo+hi)/2
        if slope(mid)>0:
            hi = mid
        else:
            lo = mid
    return dict(interval=[lo,hi],g=[slope(lo),slope(hi)])


def compare(g):
    return {f"{bits}/{stretch}":{key:p.readouts(h,g,bits,stretch) for key,h in p.H.items()}
            for bits in p.MODES for stretch in (0,1)}


def decisions(rows):
    # Bits encode membership across six inputs in listed order, never likelihoods.
    return {bits:{test:sum((1<<i) for i,key in enumerate(p.H) if data[key][test]["inside"])
                  for test in p.OBS} for bits,data in rows.items()}


def trial(key):
    direction, order = key.split("_")
    k = int(order)
    models, changes = {}, []
    t = max(p.H.values())*163/365.25
    for z in DISTANCES:
        row = models[str(z)] = {}
        for mode in p.MODES:
            f = lambda a:p.state(mode,z,direction,k,a)
            now = f(1.)
            changes.extend(abs(f(exp(dt))["g"]-now["g"]) for dt in (-t,t))
            read = compare(now["g"])
            now["inside"] = decisions(read)
            if key=="axis_4" and z==.5:
                now["ratios"] = read
            row[mode] = now
    return dict(models=models,reversal=reversal(direction,k),endpoint_g_change=max(changes))


def summary():
    samples, inputs = collect(NAME,GRID,lambda x:x["sources"]==SOURCES)
    runs = {key:samples[key,]["row"] for key in GRID["part"]}
    suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_pair")
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    flags = [] if result.wasSuccessful() else ["tests"]
    all_rates = (1<<len(p.H))-1
    for key,case in runs.items():
        if case["endpoint_g_change"]>1.e-9:
            flags.append(key+"/slope")
        for z,models in case["models"].items():
            for mode,row in models.items():
                common = row["inside"]["111/0"]
                if (set(common.values())!={all_rates} or row["inside"]["111/1"]["length"]
                    or (mode in ("000","111") and row["g"]!=0.)):
                    flags.append("/".join([key,z,mode]))
    response = {}
    for rate,h in p.H.items():
        response[rate] = {key:[v*(1.e-17 if key in ("matched","era") else 1.e-21*p.YEAR)/h
                               for v in obs["band"]] for key,obs in p.OBS.items()}
    cases = runs["axis_4"]["models"]["0.5"]
    return dict(sources=SOURCES,inputs=inputs,tests=result.testsRun,flags=flags,
                H=p.H,mask_order=list(p.H),observations=p.OBS,allowed_coefficients=response,
                endpoint_g_change=max(x["endpoint_g_change"] for x in runs.values()),
                primary={m:{k:v for k,v in x.items() if k!="ratios"} for m,x in cases.items()},
                cases=runs)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=trial(key)))
        verdict("diagnostic")
    else:
        results = summary()
        evidence("summary",results)
        verdict("gap" if results["flags"] else "diagnostic")
