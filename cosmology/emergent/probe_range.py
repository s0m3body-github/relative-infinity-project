"""An integrated Neumann solve independent of large hyperbolic quadrature weights."""
from . import scheduled, common_probe as b
from rip_queue.data import sha
import numpy as np
import json

OLD = scheduled.AREA/"common_probe_results.json"


def integrated(s,order,length):
    j = b.d.p.Grid(length*s,order)
    j.green.fill(0.)
    j.mu = b.d.MU/s
    right = j.I@j.I
    op = j.eye-j.mu**2*right
    op[:,0] -= 1.
    op[0] = j.mu**2*j.W
    right[0] = -j.W
    j.G = b.d.linear(op,right)
    j.DG = j.I@(j.mu**2*j.G+j.eye)
    return j


def diagnostic(L,n):
    out = {}
    for name,method in (("original",b.d.green),("integrated",integrated)):
        j = method(1.,n,L)
        k = 2*np.pi/L
        y = np.cos(k*j.x)
        out[name] = dict(constant=float(max(abs(j.G@np.full(j.n,-j.mu**2)-1.))),
            cosine=float(max(abs(j.G@(-(j.mu**2+k*k)*y)-y))),
            norm=float(np.max(np.sum(abs(j.G),axis=1))))
    return out


def trial(key):
    mode,typ,load,L,n = key.split("_")
    if mode=="green":
        return diagnostic(int(L),int(n))
    arg = typ,b.LOADS[load],int(L),int(n)
    if mode=="boost":
        return b.motion(*arg,integrated)
    return b.uniform(*arg,2 if mode=="new" else 0,integrated)


def reduce(rows,flags):
    old = json.loads(OLD.read_bytes())
    all_rows = old["rows"].copy()
    overlap = {}
    for key,v in rows.items():
        if "lost" in v or key.startswith("green"):
            continue
        if key in old["flags"]:
            all_rows[key] = v
        elif key in all_rows:
            a = all_rows[key]
            if key.startswith("boost"):
                overlap[key] = max(abs(v[t]["M"]-a[t]["M"]) for t in ("one","half"))
            else:
                overlap[key] = max(abs(v[t]-a[t]) for t in ("S","E","ratio","S_over_E"))
    missing = [k for k,v in all_rows.items() if "lost" in v]
    flags.extend(missing)
    panels = b.reduce(all_rows,flags)["series"]
    def summary(match):
        chosen = [v for k,v in all_rows.items() if match in k and "lost" not in v]
        field = [v for v in chosen if "scale_error" in v]
        boosts = [v for v in chosen if "one" in v]
        if not boosts or not field:
            return dict(incomplete=True)
        return dict(probes=len(field),boosts=len(boosts),
            largest_scale=max(v["scale_error"] for v in field),
            fixed_rate=max(max(abs(t) for t in v["change"]) for v in field),
            fixed_ratio=max(abs(v["ratio"]) for v in field),
            charge=max(abs(v["S_over_E"]-1) for v in field),
            derivative=max(abs(v["derivative_error"]) for v in field),
            mass=max(abs(v["one"]["normalized"]-1) for v in boosts),
            unit=max(abs(v["one"]["unit"]-1) for v in boosts),
            closure=max(abs(v["one"]["closure"]) for v in boosts))
    return dict(series=panels,recovered=[k for k in old["flags"] if k not in missing],overlap=overlap,
            long=summary("_1536_208"),all_types=summary("_768_208"))


if __name__=="__main__":
    scheduled.study("probe-range","probe_range",{"first":sha(OLD),
        **{k:sha(scheduled.AREA/k) for k in ("common_probe.py","log_dressing.py","common_scale_forecast.md")}},
        trial,reduce)
