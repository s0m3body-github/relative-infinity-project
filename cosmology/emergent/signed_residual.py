"""Test the signed residual before norms, plus an independent port exchange."""
import json
import numpy as np
from rip_queue.data import sha
from . import scheduled,slow_history as h,zero_mean as z

FILES = ["scale_complete.json","scale_complete_check.json","signed_full.json","history_validation_full.json",
         "zero_mean_results.json","scale_forecast.md","common_scale_forecast.md","test_zero_mean.py","zero_mean.py",
         "slow_history.py","carrier.py"]


def read(key):
    return json.loads((scheduled.AREA/key).read_bytes())


def rms(x):
    return float(np.mean(x*x)**.5)


def residual(series):
    R = {s:16*series[2*s]-x for s,x in series.items() if 2*s in series}
    out = {}
    for s,x in R.items():
        row = out[str(s)] = dict(signed=x.tolist(),rms=rms(x),scaled_original=s*s*rms(series[s]))
        if 2*s in R and rms(R[2*s])*rms(x)>0:
            y = R[2*s]
            row.update(factor=rms(x)/rms(y),cosine=float(x@y/np.linalg.norm(x)/np.linalg.norm(y)),
                       reversed=np.flatnonzero(x*y<0).tolist(),
                       errors={str(p):rms(x-p*y)/rms(x) for p in (4,8,64)})
    return out


def series(what,tag):
    if what=="ring":
        data = read("signed_full.json")["series"]["B"]
        assert not read("history_validation_full.json")["flags"]
        values = {int(s):np.array(v["signed"]) for s,v in data.items()}
    else:
        data = read("scale_complete.json")["series"][what]
        assert not read("scale_complete_check.json")["flags"]
        values = {int(s):np.array(v[tag]["ppm"]) for s,v in data.items()}
    return dict(results=residual(values),scaled={str(s):rms(v)*s**2 for s,v in values.items()})


def reflect(typ,n,odd,T=48):
    c = h.c
    src = c.initial(n,"base","low",0.,.5)
    rev = (-np.arange(len(src.x)))%len(src.x)
    q = np.stack([c.profile(src.x,a,.9,1.) for a in z.TYPES[typ]])
    q[:,:,0] = q[:,:,0].real
    other = q[:,::-1,rev].copy()
    tmp = np.empty_like(q)
    start = src.phi.copy()
    tap = len(rev)//2+np.array([-n,0,n])
    swap = direct = centre = 0.
    for i in range(T*n):
        c.kernel(src.z,src.phi,src.pi,n,src.kappa,0.,1)
        end = src.phi.copy()
        if odd:
            end += .01*np.sin((i+1)/n*.2)*np.sin(2*np.pi*src.x/48)
        h.prescribed(q,start,end,n,1,0,tmp)
        h.prescribed(other,start[rev],end[rev],n,1,0,tmp)
        start = end
        if (i+1)%(n//4)==0:
            u = q.sum(axis=1)[:,tap]
            v = other.sum(axis=1)[:,tap]
            scale = np.max(abs(u))
            swap = max(swap,float(np.max(abs(u-v[:,::-1]))/scale))
            direct = max(direct,float(np.max(abs(u-v))/scale))
            centre = max(centre,float(np.max(abs(u[:,1]-v[:,1]))/scale))
    return dict(exchanged=swap,unexchanged=direct,central=centre)


def trial(key):
    if key=="mean":
        data = read("zero_mean_results.json")["rows"]
        out = {}
        for name,v in data.items():
            label,n = name.rsplit("_",1)
            if n=="96":
                old = data[label+"_48"]
                out[label] = {}
                for k,r in v.items():
                    val = (4*r["observed"]-old[k]["observed"])/3
                    out[label][k] = dict(limit=val,change=val-r["observed"],error=val-r["predicted"])
        return dict(check=out)
    if key.startswith("flip"):
        _,typ,n,odd = key.split("_")
        return reflect(typ,int(n),int(odd))
    return series(*key.split("_"))


def reduce(rows,flags):
    out = {}
    for key,v in rows.items():
        if "lost" in v:
            continue
        if key=="mean":
            out["rest_error"] = max(abs(r["B"]["error"]) for r in v["check"].values())
            if any(r["B"]["limit"]>=0 for r in v["check"].values()) or out["rest_error"]>1.e-13:
                flags.append("mean")
        elif key.startswith("flip"):
            if v["exchanged"]>1.e-9:
                flags.append(key+" reflection")
        else:
            out[key] = {s:{k:x for k,x in row.items() if k!="signed"} for s,row in v["results"].items()}
    return dict(tests_by_series=out)


if __name__=="__main__":
    scheduled.study("signed-residual","signed_residual",{k:sha(scheduled.AREA/k) for k in FILES},trial,reduce)
