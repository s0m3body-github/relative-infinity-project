"""Reconstruct the inverse potential using held-out speeds and checked packet histories."""
import json
from math import sqrt, exp, expm1, log1p, atan, acos
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
import numpy as np
from rip_queue.data import sha
from . import scheduled


def turn_time(delta,v,mu):
    y = sqrt(expm1(mu*delta))
    return y*atan(y)/(mu*v)


def arrival(delta,v,mu,x):
    if not 0<=x<=delta:
        return None
    y = sqrt(expm1(mu*delta))
    return y*(atan(y)-acos(exp(.5*mu*(x-delta))))/(mu*v)


def infer(short,long):
    d1 = short[1]-20.
    d2 = long[1]-20.
    mt = brentq(lambda m:turn_time(d2,.05,m)-long[0],1.e-8,.5)
    md = brentq(lambda m:expm1(-m*d2)/expm1(-m*d1)-25,1.e-8,1.)
    escape = .05/sqrt(-expm1(-mt*d2))
    return dict(short=short,long=long,time_mu=mt,range=1/mt,escape=escape,
                t40=arrival(d2,.05,mt,20.),equal_d=2*long[0],
                slow_max=20.-log1p(-(.01/escape)**2)/mt,
                distance_mu=md,predicted_time=turn_time(d2,.05,md))


def predict(train,v,method="pchip"):
    s = np.array([a*a for a,b in train])
    r = np.array([b for a,b in train])
    if len(s)<2 or v<=0 or v*v>s[-1] or s[0]!=0 or min(np.diff(s))<=0 or min(np.diff(r))<=0:
        return None
    if method=="pchip":
        shape = PchipInterpolator(s,r,extrapolate=False)
        deriv = shape.derivative()
        peak = shape(v*v)
    else:
        peak = np.interp(v*v,s,r)
    nodes,weights = np.polynomial.legendre.leggauss(3)
    time = 0.
    for i,x in enumerate(s[:-1]):
        if x>=v*v:
            break
        lo,hi = sqrt(max(v*v-s[i+1],0.)),sqrt(v*v-x)
        if method=="linear":
            time += (hi-lo)*(r[i+1]-r[i])/(s[i+1]-x)
        else:
            y = (lo+hi)/2+nodes*(hi-lo)/2
            time += .5*(hi-lo)*(weights@deriv(np.maximum(0.,v*v-y*y)))
    return dict(peak=float(peak),time=float(time))


def score(train,v,actual):
    result = dict(speed=v,actual=actual)
    for name in ("pchip","linear"):
        p = predict(train,v,name)
        if p is None:
            return dict(result,skip="outside monotone training support")
        result[name] = p
        p.update(dt=p["time"]-actual[0],dr=p["peak"]-actual[1],
                 fraction=p["time"]/actual[0]-1)
    sub = [(q,r) for q,r in train if q<v]+[(v,actual[1])]
    if all(b[1]>a[1] for a,b in zip(sub,sub[1:])):
        result["minimum"]=sum(.5*(b[1]-a[1])/sqrt(v*v-a[0]**2) for a,b in zip(sub,sub[1:]))
    return result


def alternate(points,d,train_keys=None):
    if train_keys is None:
        train_keys = sorted(points)[::2]
    grid = [(0.,float(d))]
    for k in sorted(train_keys):
        z = points[k]
        if not z["eligible"]:
            break
        grid.append((k/1000,z["turn"][1]))
    tests = []
    for k,z in sorted(points.items()):
        if k not in train_keys:
            if z["eligible"]:
                tests.append(score(grid,k/1000,z["turn"]))
            else:
                tests.append(dict(speed=k/1000,skip="no eligible turn"))
    return dict(training=grid,tests=tests)


def read(name):
    return json.loads((scheduled.AREA/(name+"_results.json")).read_bytes())["rows"]


def trial(key):
    pair,gap,size,n = key.split("_")
    d = int(gap)
    primary = read("ring_escape")
    extra = read("excursion_limit")
    mode = "light" if pair=="AB" else "static"
    points = {}
    for kick in (5,10,15,20,30,50,80):
        q = primary[f"{pair}_{gap}_{size}_{kick}_{mode}_{n}"]
        turn = q["end"]["peak"]
        points[kick] = dict(turn=turn,eligible=bool(turn and (q["drift"] or 0.)<=.01 and
            max(q["loss"])<=1.e-7),stop=q["end"]["event"],source="original")
    for tag,q in extra.items():
        p,g,L,k,res = tag.split("_")
        if (p,g,L,res)!=(pair,gap,size,n):
            continue
        v = float(k) if pair=="AB" else (20 if k=="fixed" else 1000*q["speed"])
        points[v] = dict(turn=q["turn"],eligible=bool(q["turn"] and q["invalid"] is None
            and q["stop"] not in ("dispersion","centre speed")),stop=q["stop"],source="extended")
    out = alternate(points,d)
    out.update(scheduled=[dict(v=k/1000,**v) for k,v in sorted(points.items())])
    if pair=="AB" and size=="192":
        z = extra[f"AB_20_192_50_{n}"]
        out["exponential"] = dict(**infer(points[10]["turn"],z["turn"]),hit=z["hit"],below=z["back"])
    if pair=="AA":
        r = extra[f"AA_{d}_{size}_1000_{n}"]
        z = r["prediction"]
        esc = z["infinity"]
        out["stress"] = []
        for k,q in sorted(points.items()):
            v = k/1000
            if q["eligible"] and v<esc:
                pred = -log1p(-(v/esc)**2)/.25
                out["stress"].append(dict(v=v,dt=turn_time(pred,v,.25)-q["turn"][0],
                    dr=d+pred-q["turn"][1]))
    return out


def errors(values):
    rows = [r for r in values if "skip" not in r]
    out = dict(scored=len(rows),unscored=len(values)-len(rows))
    if rows:
        for name in ("pchip","linear"):
            q = [r[name] for r in rows]
            out[name] = {k:float(max(abs(a[k]) for a in q)) for k in ("dt","dr","fraction")}
            out[name]["median_relative"] = float(np.median([abs(a["fraction"]) for a in q]))
        out["lower_violations"] = [r["speed"] for r in rows if r.get("minimum",0.)>r["actual"][0]+.25]
    return out


def reduce(rows,flags):
    panels = {k:errors(r["tests"]) for k,r in rows.items() if "lost" not in r}
    return dict(panels=panels)


if __name__=="__main__":
    scheduled.study("turn-archive","turn_archive",{k:sha(scheduled.AREA/k) for k in (
        "turning_forecast.md","ring_escape_results.json","excursion_limit_results.json",
        "ring_escape.py","excursion_limit.py")},trial,reduce)
