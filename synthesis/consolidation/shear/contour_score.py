"""Cross the two released J0614 contours at the very same stellar state."""
from itertools import product
from pathlib import Path
import json
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from .summarize import collect
from . import contours as c

FROZEN = Path(c.t.__file__).with_name("spin.json")
INDEX = range(c.START,c.STOP+1)


def join(inputs,name,axis):
    rows = {}
    for block in c.GRID["block"]:
        for i,row in inputs[name,axis,block]["rows"].items():
            if int(i) in rows or row["mass"]!=int(i)/c.DENSITY:
                raise ValueError("ambiguous mass")
            rows[int(i)] = row
    if sorted(rows)!=list(INDEX):
        raise ValueError("missing mass")
    return rows


def segments(hits):
    bands = []
    for i in hits:
        if bands and i==bands[-1][1]+1:
            bands[-1][1] = i
        else:
            bands.append([i,i])
    return [[a/c.DENSITY,b/c.DENSITY] for a,b in bands]


def valid(r):
    return r is not None and r["window"] and min(r["square"],r["reference"])>0


def compare(first,second,mode):
    a,b = [{i:r[mode] for i,r in grid.items()} for grid in (first,second)]
    common = [i for i in INDEX if valid(a[i]) and valid(b[i])]
    all_rows = [v for grid in (a,b) for v in grid.values() if v is not None]
    anchors = {str(m):[grid[round(m*c.DENSITY)] for grid in (a,b)] for m in c.t.PSR["masses"]}
    summary = dict(anchors=anchors,usable=segments(common),
        missing=[sum(r is None for r in grid.values()) for grid in (a,b)],
        status_difference=sum(valid(a[i])!=valid(b[i]) for i in INDEX),
        error=max((abs(a[i]["radius"]-b[i]["radius"]) for i in common),default=None),
        residual=max((r["target_error"] for r in all_rows),default=None),
        closure=max((r["closure"] for r in all_rows),default=None))
    for level in ("68","95"):
        keys = ["Mauviard"+level,"Miller"+level]
        margins = {}
        individual = {}
        for key in keys:
            individual[key] = segments(i for i in common if all(
                grid[i]["edge"][key] is not None and grid[i]["edge"][key]<=0 for grid in (a,b)))
        for i in common:
            values = [grid[i]["edge"][key] for grid,key in product((a,b),keys)]
            if None not in values:
                margins[i] = max(values)
        best = min(margins,key=margins.get,default=None)
        hits = [i for i,z in margins.items() if z<=0]
        def minimum(step):
            return min((z for i,z in margins.items() if (i-c.START)%step==0),default=None)
        summary[level] = dict(individual=individual,shared=segments(hits),
            radio=segments(i for i in hits if 1.37<=i/c.DENSITY<=1.51),
            margins=[minimum(step) for step in (16,4,1)],
            closest=None if best is None else dict(mass=best/c.DENSITY,edge=margins[best],
                contours=first[best]["spans"],states=[a[best],b[best]]))
    return summary


def evaluate():
    old = json.loads(FROZEN.read_text())
    archive = c.archive()
    jobs,hashes = collect("shear-contour",c.GRID,lambda r:r["inputs"]==archive)
    flags,rows = [],{}
    for name in c.GRID["name"]:
        one,two = [join(jobs,name,axis) for axis in c.GRID["axis"]]
        rows[name] = {mode:compare(one,two,mode) for mode in ("spin","static")}
        for mode,d in rows[name].items():
            if (d["status_difference"] or d["error"] is None or d["error"]>.0001 or
                 d["residual"]>1.e-6 or d["closure"]>1.e-5):
                flags.append([name,mode,"solver"])
        if name in c.t.D["frozen_before_transfer"]:
            snap = old["selected"][name]["prior"]["third"]
            for row,km in zip(rows[name]["spin"]["anchors"]["1.44"],snap["km"],strict=True):
                if not valid(row) or abs(row["radius"]-km)>1.e-6 or [v==0 for v in row["marginal"]]!=snap["inside"]:
                    flags.append([name,"prior marginal score"])
    return dict(inputs=hashes,archive=archive,prior=sha(FROZEN),flags=flags,rows=rows,
                frozen=c.t.D["frozen_before_transfer"])


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
