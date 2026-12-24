"""Carry the mounted response through the continuous inequality by volume integration."""
from pathlib import Path
from itertools import product
import json
import sys
import unittest

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import assembly as a, bound

HERE = Path(__file__).parent
PREVIOUS = json.loads((HERE/"assembly_results.json").read_text())
CHECK = json.loads((HERE/"bound_results.json").read_text())
FILES = ("assembly_results.json","bound_results.json","mounted.py","test_mounted.py")
SOURCES = a.SOURCES | bound.SOURCES | {k:sha(HERE/k) for k in FILES}
assert all(SOURCES[k]==v for doc in (PREVIOUS,CHECK) for k,v in doc["sources"].items())
MESH = {12:64000,16:128000}
GRID = dict(part=["tests",*(f"{i}_{mode}_{n}" for i,mode,n in product(range(2),a.MODES,MESH)
                            if n==12 or mode in ("main","level","incl"))])


def instrument(i,mode,n,b):
    q = a.tu.TU[i]
    materials = a.parts(mode,n)
    rot = a.tu.rotation(q,0.,mode=="level")
    p = np.vstack([x for x,w in materials.values()])@rot
    mass = np.concatenate([w for x,w in materials.values()])
    if mode!="fixed":
        p[:,:2] -= mass@p[:,:2]/mass.sum()
    x,y,z = p.T
    inertia = mass@(x*x+y*y)
    near_far = 0.
    upper = np.zeros(len(b)-1)
    far = 0.
    for j,side in enumerate((-1,1)):
        D = side*q["sep"]*.0005
        R = q["diameter"][j]*.0005
        dz = z-(q["heights"][j]-q["pendulum"])*.001
        for sign,X,Y in ((1,D,0.),(-1,0.,D)):
            r = np.sqrt((x-X)**2+(y-Y)**2+dz**2)
            far = max(far,float(np.max(r)+R))
            h,c = x*X+y*Y,y*X-x*Y
            weight = sign*q["mass"][j]*.001*mass/inertia
            w = weight*(h/r**3-3*c*c/r**5)
            v = weight*c*c/r**4
            near_far += w.sum()
            upper += bound.enclose(r,w,v,R,b)
    return float(near_far),upper,far


def run(k):
    if k=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_mounted")
        z = unittest.TextTestRunner().run(suite)
        return dict(ok=z.wasSuccessful(),tests=z.testsRun)
    campaign,mode,n = k.split("_")
    i,n = int(campaign),int(n)
    count = MESH[n]
    b = np.linspace(0.,.16,count+1)
    row = a.measure(i,mode,n)
    c,upper,far = instrument(i,mode,n,b)
    assert c>0 and abs(c-row["coefficient"])<1.e-6 and far<.16
    limits = []
    for left,right in bound.RANGES[:-1]:
        ll,rr = (round(v/.16*count) for v in (left,right))
        assert abs(b[ll]-left)<1.e-13 and abs(b[rr]-right)<1.e-13
        limits.append(float(upper[ll:rr].max()/c)+bound.TOLERANCE)
    limits.append(0.)
    return dict(row=row,upper=limits,far=far)


def compare():
    parents,ids = collect("world-mounted-run",GRID,lambda q:q["sources"]==SOURCES)
    data = {k:v["row"] for (k,),v in parents.items()}
    tests = data.pop("tests")
    flags = [] if tests["ok"] else ["tests"]
    lower = [r["lower"] for r in CHECK["bounds"]["s_corrected_high"]["regions"]]
    for k,out in data.items():
        i,mode,n = k.split("_")
        prior = (PREVIOUS["data"][f"{i}_{mode}_8"] if n=="12" else data[f"{i}_{mode}_12"]["row"])
        r = out["row"]
        out["delta_ppm"] = r["relative_ppm"]-prior["relative_ppm"]
        out["delta_mixture"] = r["mixture_ratio"]-prior["mixture_ratio"]
        out["margins"] = [s-.350*t for s,t in zip(lower,out["upper"])]
        cal = CHECK["results"][i+"_full_high_corrected"]["tu_min"]
        factor = a.tu.TU[int(i)]["coefficient"]/r["coefficient"]
        out["excess"] = {name:.350*z*factor-CHECK["stanford_upper"]
                         for name,z in cal.items() if name in ("conventional","printed")}
        if abs(out["delta_ppm"])>1.e-3:
            flags.append(k+"/refine")
        if min(out["margins"]+list(out["excess"].values()))<=0:
            flags.append(k+"/inequality")
    ratio = data["0_main_16"]["row"]["coefficient"]/data["1_main_16"]["row"]["coefficient"]
    return dict(tests=tests,inputs=ids,sources=SOURCES,flags=flags,data=data,lower=lower,mesh=MESH,
                ratio=ratio,ratio_residual=ratio-PREVIOUS["observed"],
                max_delta_ppm=max(abs(v["delta_ppm"]) for v in data.values()),
                max_delta_mixture=max(abs(v["delta_mixture"]) for v in data.values()),
                min_excess=min(min(v["excess"].values()) for v in data.values()))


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
