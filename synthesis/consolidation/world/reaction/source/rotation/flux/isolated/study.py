"""Compare static calibrations at fixed pitch without a time history."""
import json
from pathlib import Path
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from .. import compare
from . import green as g

HERE = Path(__file__).resolve().parent
RECIPE = HERE.parents[7]/"rip_queue/recipes/world-isolated-static-run.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = ("protocol.md","green.py","test_green.py","study.py","../adjusted_results.json",
         "../resolution.json","../../boundary_results.json")
SOURCES = {**{f"../{k}":v for k,v in compare.SOURCES.items()},**{k:sha(HERE/k) for k in FILES},
           "static_recipe":sha(RECIPE)}


def run(key):
    if key=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_green")
        result = unittest.TextTestRunner(verbosity=2).run(suite)
        return dict(ok=result.wasSuccessful(),tests=result.testsRun)
    n,w,shape,pl = key.split("-")
    n,w = int(n),int(w)
    sources = {axis:g.Source(n,w,shape,pl,axis) for axis in g.l.NORMALS}
    radius = sources["axis"].radius
    orders = (4*radius+48,4*radius+96)
    kernels = {i:g.infinite(radius,k) for i,k in zip((-1,0),orders)}
    kernels.update({L:g.periodic(radius,n*L) for L in (1,2,3,4,8) if n*L<=512})
    rows = {}
    check = np.max([g.identity(*pair,n*max(j,0)) for j,pair in kernels.items()],axis=0)
    errors = dict(inverse=float(check[0]),square=float(check[1]),quadrature=0.)
    for axis,source in sources.items():
        fields = {L:source.read(pair,max(L,0)) for L,pair in kernels.items()}
        errors["quadrature"] = max(errors["quadrature"],g.gap(fields.pop(-1),fields[0]))
        rows[axis] = {str(L):{k:v.tolist() for k,v in f.items()} for L,f in fields.items()}
    return dict(rows=rows,orders=orders,errors=errors)


def score():
    data,ids = collect("world-isolated-static-run",GRID,lambda x: x["sources"]==SOURCES)
    old = json.loads((HERE/"../../boundary_results.json").read_bytes())["rows"]
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] else ["tests"]
    maximum,rows,orders = {},{},{}
    direct = 0
    def verify(label,x):
        maximum[label] = max(maximum.get(label,0.),float(x))
        if not np.isfinite(x) or x>1.e-10:
            flags.append([key,label,float(x)])
    for key in GRID["part"][1:]:
        z = data[key,]["row"]
        orders[key] = z["orders"]
        for label,x in z["errors"].items():
            verify(label,x)
        for axis,results in z["rows"].items():
            rows[f"{key}-{axis}"] = results
        for L,f in z["rows"]["axis"].items():
            other = old.get(f"{key}-clock-{L}-0")
            if other is None:
                continue
            direct += 1
            for k,scale in (("B",1.),("D",g.s.t.OMEGA**2)):
                change = np.array(f[k])-z["rows"]["axis"]["1"][k]
                verify(k,g.l.peak(change-other["d"+k])/g.s.t.r.MASSES[0]/scale)
    if not direct or len(rows)!=4*(len(GRID["part"])-1):
        flags.append("missing controls")
    return dict(sources=SOURCES,inputs=ids,tests=tests,flags=flags,maximum=maximum,
                direct=direct,orders=orders,rows=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        fail = not z.get("ok",True) or max(z.get("errors",{}).values(),default=0.)>1.e-10
    else:
        z = score()
        evidence("summary",z)
        fail = bool(z["flags"])
    verdict("gap" if fail else "diagnostic")
