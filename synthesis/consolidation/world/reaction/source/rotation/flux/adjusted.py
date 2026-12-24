"""Measure the longer orbital generator directly across the same physical cuts."""
import json
from pathlib import Path
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from ... import combined as c
from . import current,release as model,study

HERE = Path(__file__).resolve().parent
RECIPE = HERE.parents[6]/"rip_queue/recipes/world-flux-adjusted-run.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = ("matched.json","adjusted.md","adjusted.py","test_adjusted.py","response.py",
         "compare.py","response_tests.json")
SOURCES = {**study.SOURCES,**{k:sha(HERE/k) for k in FILES},"adjusted":sha(RECIPE)}
REFERENCES = {x["key"]:x for x in json.loads((HERE/"matched.json").read_bytes())}


class Extended(current.Meter):
    def fields(self,u):
        lu,g,s = super().fields(u)
        correction = super().fields(g-s)[0]
        g += (4*(c.ALPHA+1/24)/self.n**2)*correction
        return lu,g,s

    def cut(self,r,*args):
        if r>=self.n//2-9:
            raise ValueError("the corrected orbital generator needs nine sites of clearance")
        return super().cut(r,*args)


def run(key):
    if key=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromNames(
            [__package__+".test_adjusted",__package__+".test_flux"])
        result = unittest.TextTestRunner().run(suite)
        return dict(ok=result.wasSuccessful(),tests=result.testsRun)
    n,w,shape,pl,normal,step,m,launch,rule = key.split("-")
    assert int(n)//4>=int(n)//int(w)-1+11
    z = model.run(int(n),int(w),shape,pl,normal,step,int(m),launch,rule,meter_class=Extended)
    k = model.LAUNCH.index(launch)
    ref = REFERENCES["-".join((n,w,shape,pl,normal))]
    expected = ref["adjusted"][k]
    tr = np.asarray(z["trace"])
    z["error"].update(spectral_peak=abs(z["peak"]["defect"]-abs(expected[0])),
                      spectral_end=abs(float(tr[-1,7])-expected[1]),
                      spectral_static=abs(float(tr[-1,5])-expected[5]),
                      spectral_component=abs(float(tr[-1,6])-expected[6]))
    z["original_peak"] = abs(ref["original"][k][0])
    z["spectral_job"] = ref["job"]
    return z


def score():
    data,ids = collect("world-flux-adjusted-run",GRID,lambda x: x["sources"]==SOURCES)
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] else ["tests"]
    maximum,rows,changes = {},{},{}
    for (key,),packet in data.items():
        if key=="tests":
            continue
        z = packet["row"]
        for k,x in z["error"].items():
            maximum[k] = max(maximum.get(k,0.),x)
            if not np.isfinite(x) or x>1.e-10:
                flags.append([key,k,x])
        launch = key.split("-")[-2]
        change = z["peak"]["defect"]-z["original_peak"]
        label = "larger" if change>1.e-10 else ("smaller" if change< -1.e-10 else "within_tolerance")
        group = changes.setdefault(launch,dict(larger=0,smaller=0,within_tolerance=0))
        group[label] += 1
        rows[key] = {k:v for k,v in z.items() if k not in ("trace","error")}
        rows[key]["end"] = z["trace"][-1]
    return dict(sources=SOURCES,inputs=ids,tests=tests,flags=flags,maximum=maximum,
                columns=study.COLUMNS,cut_columns=study.CUT,changes=changes,rows=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        verdict("gap" if not z.get("ok",True) or max(z.get("error",{"test":0}).values())>1.e-10
                else "diagnostic")
    else:
        z = score()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
