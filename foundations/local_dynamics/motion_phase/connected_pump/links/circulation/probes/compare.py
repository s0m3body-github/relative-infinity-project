"""Reduce time-labelled segments, keeping the dwell itself out of paired ramp samples."""
import sys
import json
from pathlib import Path
import itertools
import rip_queue
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from . import maps, mapcheck

KEYS = ("camera","boundary","cell_flux","band0","band1","centroid")
METHODS = ("local","wave")


def protocol(arm):
    if arm=="bare":
        return 0,0.,1,0.
    loc = 4 if arm.startswith("pre") else 6
    neg = arm.endswith(("Mirror","Back"))
    if arm.endswith("Back"):
        loc = 20-loc
    return loc, .75 if arm.endswith("Long") else .25, -1 if neg else 1, 10. if arm.endswith("Shift") else 0.


def run(ms, level, arm):
    v = maps.run(float(ms), *protocol(arm), maps.grid(level))
    return dict(ms=ms,level=level,arm=arm,**v)


def contrast(a,b,method):
    x = [v for v in a["trace"] if not v["hold"]]
    y = [v for v in b["trace"] if not v["hold"]]
    if len(x)!=20 or len(y)!=20 or abs(x[-1]["ms"]-y[-1]["ms"])>1.e-8:
        raise ValueError("unmatched endpoint")
    return {str(i):{k:x[i-1][method][k]-y[i-1][method][k] for k in KEYS}
            for i in (5,7,10,15,20)}


def score(name):
    packets, hashes = parents(name)
    plan = json.loads((Path(rip_queue.__file__).parent/"studies"/(name+".json")).read_text())["stages"][0]["grid"]
    data = {}
    for params,files in packets:
        q = files["map.json"]
        key = tuple(params[k] for k in ("ms","level","arm"))
        if any(params[k]!=q[k] for k in params) or key in data:
            raise ValueError("wrong map")
        data[key] = q
    if set(data)!=set(itertools.product(*(plan[k] for k in ("ms","level","arm")))):
        raise ValueError("incomplete map scan")
    out = {}
    for ms in plan["ms"]:
        out[ms] = {}
        for level in plan["level"]:
            g = {k:data[ms,level,k] for k in plan["arm"]}
            pairs = {}
            for suffix in ("","Long","Shift","Mirror","Back"):
                if "pre"+suffix not in g:
                    continue
                a,b = g["pre"+suffix],g["post"+suffix]
                differences = {m:contrast(a,b,m) for m in METHODS}
                differences["endpoint_gap"] = {k:differences["local"]["20"][k]
                                                -differences["wave"]["20"][k] for k in KEYS}
                pairs[suffix or "base"] = differences
            checks = {}
            if "pre" in g and "preShift" in g:
                for arm in ("pre","post"):
                    for m in METHODS:
                        z = g[arm]["last"][m]
                        checks[arm+"-"+m] = dict(shift={k:g[arm+"Shift"]["last"][m][k]-z[k] for k in KEYS},
                            mirror={k:g[arm+"Mirror"]["last"][m][k]+(-1 if k.startswith("band") else 1)*z[k] for k in KEYS})
            out[ms][level] = dict(pairs=pairs,checks=checks,
                maps={k:q["last"]["map_error"] for k,q in g.items()},
                max_edge=max(row[m]["edge"] for q in g.values() for row in q["trace"] for m in METHODS),
                max_flux_error=max(q["cut_error"] for q in g.values()),
                max_norm_error=max(q["max_action_error"] for q in g.values()))
    return dict(rows=out,inputs=hashes)


if __name__=="__main__":
    mode,*args=sys.argv[1:]
    if mode=="trial":
        evidence("map",run(*args))
    else:
        mapcheck.checks()
        evidence("summary",score(*args))
    verdict("diagnostic")
