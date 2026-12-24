"""Refinement of the rotation instrument alone for all seven held preparations."""
import json
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import response as s,study

HERE = study.HERE
RECIPE = HERE.parents[6]/"rip_queue/recipes/world-flux-resolution-run.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = ("response.py","test_response.py","response_check.py","response_tests.json",
         "refinement.md","anchors.json","compare.py")
SOURCES = {**study.SOURCES,**{k:sha(HERE/k) for k in FILES},"resolution":sha(RECIPE)}
COLUMNS = ["signed_peak","end","scalar","momentum","stress","static","component",
           "without_component_peak"]


def run(key):
    n,w,shape,pl,normal = key.split("-")
    n,w = int(n),int(w)
    bank = s.bank(n,w,shape,pl,normal)
    steps = ["clock"]
    if n in (64,128,192,256) and normal in ("axis","body"):
        steps.append("half")
    if n in (64,128,256) and normal=="axis":
        steps.append("quarter")
    rows,errors = {},{}
    for step in steps:
        prepared = s.kernels(bank,n,step)
        for mass in (0,1):
            values = s.compare(bank,n,step,mass,prepared)
            label = f"{step}-{mass}"
            curves = values["curves"]
            checks = dict(inertia=values["inertia_error"],
                          reversal=s.r.peak(curves[:,:,2]+curves[:,:,3]))
            if normal=="axis":
                checks["pure"] = s.r.peak(curves[:,:,:2])
            errors[label] = checks
            readings = {}
            for k,rule in enumerate(s.NAMES):
                launches = []
                for i in range(len(s.r.LAUNCH)):
                    a,stat,component,total = curves[k,:,i].T
                    end = values["parts"][k,-1,:,i]
                    launches.append([float(total[np.argmax(abs(total))]),float(total[-1]),
                                     *end.tolist(),float(stat[-1]),float(component[-1]),
                                     s.r.peak(total-component)])
                readings[rule] = launches
            rows[label] = readings
    return dict(rows=rows,errors=errors)


def score():
    data,ids = collect("world-flux-resolution-run",GRID,lambda x: x["sources"]==SOURCES)
    tests = json.loads((HERE/"response_tests.json").read_bytes())
    flags = [] if tests["ok"] else ["tests"]
    maximum,rows,axes = {},{},{}
    for (key,),packet in data.items():
        z = packet["row"]
        for label,err in z["errors"].items():
            for kind,x in err.items():
                maximum[kind] = max(maximum.get(kind,0.),x)
                if not np.isfinite(x) or x>1.e-10:
                    flags.append([key,label,kind,x])
            readings = z["rows"][label]
            rows[key+"-"+label] = readings
            if label=="clock-0":
                axes[key] = {rule:dict(zip(("rest","forward","reverse"),
                                           [launch[0] for launch in full[4:]]))
                             for rule,full in readings.items()}
    return dict(sources=SOURCES,inputs=ids,tests=tests,flags=flags,maximum=maximum,
                columns=COLUMNS,launches=s.r.LAUNCH,main=axes,rows=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        verdict("gap" if any(max(e.values())>1.e-10 for e in z["errors"].values()) else "diagnostic")
    else:
        z = score()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
