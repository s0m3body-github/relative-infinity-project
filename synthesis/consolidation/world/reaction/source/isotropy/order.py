"""Refinement order of the odd angular peak on meshes finer than the archived 512."""
import json
from math import log
import sys
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import moment as mo

HERE = mo.HERE
RECIPES = {k:HERE.parents[5]/f"rip_queue/recipes/world-torque-order-{k}.json" for k in ("run","fine")}
GRIDS = {k:dict(part=json.loads(v.read_bytes())["parameters"]["part"]["choices"])
         for k,v in RECIPES.items()}
SOURCES = {**mo.SOURCES,"order.py":sha(HERE/"order.py"),
           **{"order-"+k:sha(v) for k,v in RECIPES.items()},
           "archive":sha(HERE/"moment_results.json")}
NAMES = (mo.BASE,mo.NEW)
# Frozen on 30 December 2026 before any mesh above 512 was run. From the
# archived 384 -> 512 pair the extended eight-site peak fell at order
# 6.0 (R=1/16) and 5.6 (R=1/32). A physical recipient would leave a plateau.
FORECAST = dict(order=5.,reference=512,
                statement="every extended_eight odd peak keeps falling at order >= 5 "
                          "from 512 to the finest completed mesh, in both steps and masses")


def run(part):
    z = mo.run(part)
    rows = {k:{n:{q:x["readings"][n][q] for q in ("odd","peak","end","first","at")}
               for n in NAMES} for k,x in z["rows"].items()}
    return dict(errors=z["errors"],meshes=z["meshes"],rows=rows)


def score(kind):
    GRID = GRIDS[kind]
    data,ids = collect("world-torque-order-"+kind,GRID,lambda z:z["sources"]==SOURCES)
    old = json.loads((HERE/"moment_results.json").read_bytes())["rows"]
    table,flags = {},[]
    for key,x in old.items():
        model,n,w,shape,pl,axis,step,i = key.split("-")
        if (pl,axis)==("eight","axis"):
            for name in NAMES:
                table.setdefault("-".join((model,w,shape,step,i,name)),{})[int(n)] = x[name]["odd"]
    errors = {}
    for (part,),r in data.items():
        errors[part] = r["row"]["errors"]
        if max(r["row"]["errors"].values())>mo.TOL:
            flags.append([part,"errors"])
        for key,x in r["row"]["rows"].items():
            model,n,w,shape,pl,axis,step,i = key.split("-")
            for name in NAMES:
                col = table.setdefault("-".join((model,w,shape,step,i,name)),{})
                if int(n) in col:
                    raise ValueError(key)
                col[int(n)] = x[name]["odd"]
    series,met,missed = {},[],[]
    new = {int(p.split("-")[1]) for p in GRID["part"]}
    for tag,col in sorted(table.items()):
        ns = sorted(col)
        peak = [col[n][0] for n in ns]
        orders = [None if not peak[j] or not peak[j+1] else
                  log(abs(peak[j]/peak[j+1]))/log(ns[j+1]/ns[j]) for j in range(len(ns)-1)]
        series[tag] = dict(n=ns,peak=peak,end=[col[n][1] for n in ns],orders=orders,
                           sign_changes=sum(a*b<0 for a,b in zip(peak,peak[1:])))
        fine = [n for n in ns if n in new]
        if tag.endswith(mo.NEW) and fine:
            a,b = col[FORECAST["reference"]][0],col[fine[-1]][0]
            order = log(abs(a/b))/log(fine[-1]/FORECAST["reference"]) if a and b else None
            series[tag]["forecast_order"] = order
            (met if order is None or order>=FORECAST["order"] else missed).append(tag)
    return dict(sources=SOURCES,inputs=ids,forecast=FORECAST,flags=flags,met=met,
                missed=missed,errors=errors,series=series,tolerance=mo.TOL,
                unit="odd forward peak in units of M Omega per unit kick")


if __name__=="__main__":
    if sys.argv[1] not in GRIDS:
        z = run(sys.argv[1])
        evidence("reading",dict(parameters=dict(part=sys.argv[1]),sources=SOURCES,row=z))
        fail = max(z["errors"].values())>mo.TOL
    else:
        z = score(sys.argv[1])
        evidence("summary",z)
        fail = bool(z["flags"] or z["missed"])
    verdict("gap" if fail else "diagnostic")
