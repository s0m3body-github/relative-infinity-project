"""Interfere the surviving pair and compare the two-port ratio at the recorded orders."""
from math import exp,sqrt
import json
import numpy as np
from scipy.optimize import brentq
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from ... import count
from . import ladder as l

ARCHIVE = json.loads((l.HERE/"split_results.json").read_bytes())
POINTS = ARCHIVE["observations"]


def evaluate(matrix,width,waiting):
    v,s,q,ar,ai,br,bi,cr,ci,*survival = matrix.T
    a,b,c = ar+1j*ai,br+1j*bi,cr+1j*ci
    g = s*np.exp(-.5*(v/width)**2)
    dv = np.diff(v)
    g *= .5*(np.r_[dv,0.]+np.r_[0.,dv])
    g /= g.sum()
    stay = {2:np.ones_like(v)}
    stay.update(zip(count.ORDERS[1:],survival if waiting else [1.]*4))
    high,low = g*abs(b)**2*q**44,g*abs(a)**2*stay[90]
    def rms(f):
        return sqrt(float(f@v**2/f.sum()))
    instant = np.argmin(abs(v))
    split = dict(peak=float(high[instant]/low[instant]),rms=rms(high)/rms(low),
                 area=float(high.sum()/low.sum()),initial=float(g@abs(b)**2/(g@abs(a)**2)),
                 true_peak=float((high/np.gradient(v)).max()/(low/np.gradient(v)).max()))
    ds,dt,zs,zt = l.ports(a,b,c)
    orders = {}
    for n in count.ORDERS:
        k = str(n)
        w = g*q**(n-1)*stay[n]**2
        d,t,z,y = float(w@ds),float(w@dt),complex(w@zs),complex(w@zt)
        if n==2:
            ref = t
        C = l.contrast(d,t,z,y)
        obs = POINTS[k]
        life = {str(L):count.compare(t/ref*exp(-(n-2)/L),obs["count"]) for L in (55,75,95)}
        row = dict(count=life,contrast=count.compare(C,obs["contrast"]),
                   total_modulation=abs(y)/t,velocity_rms=rms(w*dt))
        if "time" in obs:
            def crossed(u):
                e = w*np.exp(1j*(n*l.K/2*1.e-9*u)*v)
                return l.contrast(d,t,complex(e@zs),complex(e@zt))-C*exp(-.5)
            right = next((i*.5 for i in range(1,401) if crossed(i*.5)<=0),None)
            assert right
            row["time"] = count.compare(brentq(crossed,right-.5,right),obs["time"])
        orders[k] = row
    return dict(split=split,orders=orders)


def changes(x,y):
    result = {"area":abs(x["split"]["area"]-y["split"]["area"])}
    for k in ("count","contrast","time"):
        def get(a):
            p = a[k]
            return p["75"]["predicted"] if k=="count" else p["predicted"]
        result[k] = max(abs(get(z)-get(y["orders"][n])) for n,z in x["orders"].items() if k in z)
    return result


def compare():
    data,digests = collect("world-ladder-run",l.GRID,lambda r:r["sources"]==l.SOURCES)
    rows = {k:r["row"] for (k,),r in data.items()}
    packet = next(iter(rows.values()))
    cal,parents = packet["calibration"],packet["parents"]
    assert all(r["calibration"]==cal and r["parents"]==parents for r in rows.values())
    tests = cal["tests"]
    flags = [] if tests["ok"] else ["tests"]
    readings = {}
    for mode,res in l.GROUPS:
        matrix = np.concatenate([np.array(rows[f"{mode}_{res}_{i}"]["matrix"]) for i in range(l.CHUNKS)])
        assert np.array_equal(matrix[:,0],l.velocities(res))
        assert np.isfinite(matrix).all()
        for w in count.WIDTHS:
            readings[f"{mode}/{res}/{w}"] = evaluate(matrix,w,True)
            if res=="hi":
                readings[f"{mode}/inert/{w}"] = evaluate(matrix,w,False)
    limits = {"count":.001,"contrast":.001,"time":.08,"area":.001}
    refinement = {}
    for mode,res in l.GROUPS:
        if res=="hi":
            continue
        key = mode+"/"+res
        comparisons = [changes(readings[f"{key}/{w}"],readings[f"{mode}/hi/{w}"]) for w in count.WIDTHS]
        refinement[key] = {k:max(c[k] for c in comparisons) for k in limits}
        if any(refinement[key][k]>limit for k,limit in limits.items()):
            flags.append(key)
    overview = {}
    for mode in l.MODES:
        group = [readings[f"{mode}/hi/{w}"] for w in count.WIDTHS]
        def band(xs):
            x = list(xs)
            return [min(x),max(x)]
        summary = {k:band(row["split"][k] for row in group) for k in ("peak","area","rms","initial")}
        for n in POINTS:
            by = [row["orders"][n] for row in group]
            stats = {k:band(r[k]["predicted"] for r in by) for k in ("contrast","time") if k in by[0]}
            stats["count"] = {L:band(r["count"][L]["predicted"] for r in by) for L in ("55","75","95")}
            stats["modulation"] = max(r["total_modulation"] for r in by)
            stats["waiting_change"] = max(abs(row["count"]["75"]["predicted"]-
                readings[f"{mode}/inert/{w}"]["orders"][n]["count"]["75"]["predicted"])
                for w,row in zip(count.WIDTHS,by))
            stats["both"] = [[w,L] for w,r in zip(count.WIDTHS,by) for L,h in r["count"].items()
                            if abs(h["pull"])<=2 and abs(r["contrast"]["pull"])<=2]
            summary[n] = stats
        overview[mode] = summary
    return dict(inputs=digests,calibration_inputs=parents,sources=l.SOURCES,calibration=cal,tests=tests,
                flags=flags,refinement=refinement,maximum_reciprocity_error=max(r["reciprocity"] for r in rows.values()),
                observations=POINTS,overview=overview,readings=readings)


if __name__=="__main__":
    z = compare()
    evidence("summary",z)
    verdict("gap" if z["flags"] else "diagnostic")
