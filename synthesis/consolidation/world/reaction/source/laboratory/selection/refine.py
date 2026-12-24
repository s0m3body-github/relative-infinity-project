"""Separate velocity and pulse discretization and check the measured loss interval."""
from itertools import product
import json
from . import count as m
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
import sys


SOURCES = m.SOURCES|{k:sha(m.HERE/k) for k in ("refine.py","count_results.json")}
MODES = ("fine","pulse","velocity")
GRID = dict(part=["tests",*(f"{w}-{n}-{r}" for w,n,r in product(m.WIDTHS,m.ORDERS,MODES))])


def run(k):
    if k=="tests":
        return m.run(k)
    w,n,res = k.split("-")
    return m.beam(float(w),int(n),res)


def score():
    data,ids = collect("world-pulse-refine-run",GRID,lambda z:z["sources"]==SOURCES)
    old = json.loads((m.HERE/"count_results.json").read_bytes())
    rows = {k:v["row"] for (k,),v in data.items()}
    tests = rows.pop("tests")
    flags = [] if tests["ok"] else ["tests"]
    points = m.measurements()
    if {str(k):p for k,p in points.items()}!=old["observations"]:
        raise ValueError("Reference readings changed.")
    results,deltas = {},{}
    for w,n in product(m.WIDTHS,m.ORDERS):
        key = f"{w}-{n}"
        a = old["results"][key]
        b = rows[key+"-fine"]
        for mode in MODES:
            y = rows[f"{key}-{mode}"]
            for field in ("time","curvature","contrast","survival","width","coherent","count"):
                def value(x):
                    return x["number"]["75"] if field=="count" else x[field]
                diff = abs(value(y)-value(a))
                for label in ([field,"measured_time"] if field=="time" and n>=30 else [field]):
                    tag = mode+"/"+label
                    if tag not in deltas or diff>deltas[tag]["change"]:
                        deltas[tag] = dict(change=diff,setting=key)
        target = points[n]
        count = target["count"]
        limit = 2*count["high"]-count["value"]+.005*count["value"]
        lower = b["number"]["55"]
        row = dict(min_prediction=lower,observed_upper=limit,minimum_excess=lower-limit,
                   count_pulls={L:m.compare(val,count) for L,val in b["number"].items()},
                   contrast=m.compare(b["contrast"],target["contrast"]))
        if "time" in target:
            for field in ("time","curvature"):
                row[field] = m.compare(b[field],target["time"])
        results[key] = b|dict(comparison=row)
    for mode in MODES:
        if deltas[mode+"/time"]["change"]>.08 or deltas[mode+"/count"]["change"]>.001:
            flags.append(mode)
    ranges = {}
    for n in m.ORDERS:
        items = [results[f"{w}-{n}"] for w in m.WIDTHS]
        def endpoints(values):
            return [min(values),max(values)]
        r = dict(count_excess=endpoints([p["comparison"]["minimum_excess"] for p in items]),
                 count_55=endpoints([p["number"]["55"] for p in items]),
                 count_75=endpoints([p["number"]["75"] for p in items]),
                 width=endpoints([p["width"] for p in items]),
                 contrast=endpoints([p["contrast"] for p in items]),
                 time=endpoints([p["time"] for p in items]))
        if n>=30:
            r["timing_pull"] = endpoints([p["comparison"]["time"]["pull"] for p in items])
        ranges[n] = r
    return dict(inputs=ids,sources=SOURCES,grid=GRID,flags=flags,initial_flags=old["flags"],
                checks=tests,resolution=deltas,ranges=ranges,results=results)


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        z = run(part)
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=z))
        verdict("diagnostic" if z.get("ok",True) else "gap")
    else:
        z = score()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
