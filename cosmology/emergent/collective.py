"""Independent clock and momentum readings at fixed incident-field calibration."""
from . import scheduled, remote_source as r, common_probe as b
from rip_queue.data import sha
from unittest.mock import patch
import json
import numpy as np

X,Y = b.TYPES["XC"]
TYPES = dict(**b.TYPES,XX=(X,X),YY=(Y,Y),XXY=(X,X,Y))
ARCHIVE = scheduled.AREA/"remote_source_results.json"


def convert(R,L=None):
    f = 1.
    if L is not None:
        z = b.d.MU*L
        f -= z/np.sinh(z)
    return float(1/(1+2*(1/R-1)/f))


def distance(typ):
    j = b.d.p.Grid(384,208)
    x,W,I = j.x,j.W,j.I
    rho = np.zeros_like(x)
    for angle in TYPES[typ]:
        u,v = b.d.p.c.profile(x,angle,1.,1.)
        rho += 2*(u.conj()*v).real
    inside = x*(I@rho)-I@(x*rho)
    outside = (W-I)@(x*rho)-x*((W-I)@rho)
    return float(.5*W@(rho*(inside+outside+x*(W@rho)+W@(x*rho))))


def trial(key):
    with patch.dict(b.TYPES,TYPES):
        return r.trial(key)


def reduce(rows,flags):
    archive = json.loads(ARCHIVE.read_bytes())
    if archive["flags"] or archive["rows"].keys() & rows.keys():
        raise ValueError("archive flags or duplicate inputs")
    all_rows = dict(archive["rows"],**rows)
    summary = r.reduce(all_rows,flags)
    panels = {}
    dist = {t:distance(t) for t in TYPES}
    for k,v in summary["series"].items():
        typ,load,scale,length = k.split("_")
        L,s = int(length),int(scale)
        rate = np.array(v["rate"])
        R = v["mechanical"]
        model = v["prediction"]
        E = 4*np.sum(np.sin(TYPES[typ]))
        first = b.LOADS[load]*b.d.MU/s*dist[typ]/E*model["centre"]*model["rate"]**3
        obs = rate-model["rate"]
        drift = rate-convert(R,L)
        panels[k] = dict(C=rate.tolist(),R=R,model=model,first=float(first),
            error=obs.tolist(),corrected=(obs-first).tolist(),isolated=(rate-convert(R)).tolist(),
            residual=drift.tolist(),weak=((1-rate)/(1-R)).tolist(),mesh=v["mesh"],rate_mesh=v["rate_mesh"])
    for k,v in panels.items():
        t,l,s,L = k.split("_")
        earlier = panels.get(f"{t}_{l}_{int(s)//2}_{L}")
        if earlier is not None:
            v["factors"] = {name:[a/b if abs(b)>1.e-14 else None for a,b in zip(earlier[name],v[name])]
                            for name in ("error","corrected","residual")}
    stats = {}
    for scale in (1,8,32,64,128,256):
        vals = [v for k,v in panels.items() if k.endswith(f"_{scale}_768") and k.split("_")[0] in b.TYPES]
        if len(vals)!=21:
            flags.append("missing comparisons "+str(scale))
            continue
        def largest(key):
            return max(abs(a) for v in vals for a in v[key])
        weak = [a for k,v in panels.items() if k.endswith(f"_weak_{scale}_768")
                and k.split("_")[0] in b.TYPES for a in v["weak"]]
        stats[scale] = dict(groups=len(vals),clock=max(v["rate_mesh"] for v in vals),
            R=max(v["mesh"] for v in vals),raw=largest("error"),first=largest("corrected"),
            isolated=largest("isolated"),residual=largest("residual"),weak=[min(weak),max(weak)])
    base = {t:panels[t+"_strong_128_768"]["R"] for t in ("X","C")}
    return dict(series=panels,stats=stats,dist=dist,checks=summary["checks"],
                eta=2*(base["X"]-base["C"])/(base["X"]+base["C"]))


if __name__=="__main__":
    scheduled.study("collective","collective",{k:sha(scheduled.AREA/k) for k in (
        "remote_source.py","remote_source_results.json","collective_forecast.md","log_dressing.py",
        "common_probe.py","probe_range.py","cancellation.py")},trial,reduce)
