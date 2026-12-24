"""Invert a decay rate, then test the mass ratio on separate Gemini exposures."""
from collections import Counter
import io
import json
from math import hypot,pi
import sys
import unittest
from unittest.mock import patch

import numpy as np
from scipy.optimize import brentq

from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from gravity.compact_binary.j0651.secondary.quadrature import diagnostics as timing
from ....photometry import common
from . import scale as s
from .scale import F,h,t,o,fits,HERE

CSS=common.OBS/"data/css41177.json"
SOURCE=dict(previous=s.SOURCE,files={str(p):sha(p) for p in
           (HERE/"ratio.py",HERE/"test_ratio.py",HERE/"ratio.md",CSS,timing.__file__)})
P=h.r.P
GOAL=float(h.CLOCKS["eclipses"][0])
GRID=s.GRID
PAIRS=("original",*o.LAWS)
OFFSETS=("fit","circular","early","late","zero","reversed")


def delay(k1,k2,e=0.):
    return float(timing.circular_eclipse_delay(P,k1,k2)+2*P*e/pi)


def equivalent(value):
    return float(timing.eccentricity_projection(P,value))


def control():
    data=json.loads(CSS.read_bytes())
    p=data["period_days"]*86400
    pred=timing.circular_eclipse_delay(p,data["primary_amplitude_kms"],
                                     data["secondary_amplitude_kms"])
    res=data["secondary_delay_s"]-data["published_circular_delay_s"]
    sd=hypot(data["secondary_delay_sd_s"],data["published_circular_sd_s"])
    return dict(prediction=pred,residual=res,sigma=sd,z=res/sd)


def magnitude(theta,k2,law):
    args=(theta[9],k2,*theta[:3])
    speed=o.speed(*args)
    lag=.05 if law=="transport" else 1.
    power=1 if law=="prompt" else t.direct(h.r.b.geometry(*args),[lag]*2)
    return float(speed["G"]*power/(1-.95*speed["feedback"]))


def evaluate(theta,k2):
    k1=float(theta[9])
    state=[float(x) for x in h.r.b.geometry(k1,k2,*theta[:3])]
    obs=(*state,k1)
    cuts={box:[label for label,cut,x in zip(("M1","M2","R1","R2","i","K1"),
           h.box(box,2),obs,strict=True) if not cut.contains(F(x))] for box in h.BOXES}
    z=h.a.unrestricted(state)
    m=[z["m1"],z["m2"]]
    radii=[z["r1"],z["r2"]]
    freq=[h.frequency(*pair) for pair in zip(m,radii,strict=True)]
    f=sum(k*v for k,v in zip(t.K,t.feedback(*m,*radii),strict=True))
    gr=-z["reference"]/(1-F(19,20)*f)
    mag=dict(prompt=gr,frozen=gr*t.power(m,freq,[F(1)]*2),
             transport=gr*t.power(m,freq,[F(1,20)]*2))
    rates={k:t.rate(v) for k,v in mag.items()}
    for key,v in rates.items():
        if abs(magnitude(theta,k2,key)+v["signed"])>1.e-9:
            raise ArithmeticError("independent mass reconstruction")
    return dict(k1=k1,k2=k2,state=state,failed=cuts,delay=delay(k1,k2),rates=rates,
                heat=t.heat(m,mag["transport"],[F(19,400)]*2))


def solutions(rec):
    th=rec["theta"]
    out=dict(original=evaluate(th,rec["k2"]))
    for law in o.LAWS:
        def err(k):
            return magnitude(th,k,law)-GOAL
        grid=list(range(220,501,5))
        v=[err(k) for k in grid]
        brackets=[(a,b) for a,b,x,y in zip(grid,grid[1:],v,v[1:]) if x*y<=0]
        if not brackets:
            raise ArithmeticError("inverse outside domain")
        k2=brentq(err,*brackets[0],xtol=1.e-10)
        out[law]=evaluate(th,float(k2))
        out[law]["brackets"]=brackets
        if abs(out[law]["rates"][law]["signed"]+GOAL)>1.e-9:
            raise ArithmeticError("inverse accuracy")
    return out


def instrument(g,rec):
    setting,r,shape=rec["name"].split("/")
    radius=int(r)
    fold=rec["fold"]
    base=g.Photometry(fits.DATA)
    data,held=fits.instrument(g,base,setting,fold,radius)
    params=dict(setting=setting,fold=fold,radius=radius)
    levels,=[row["levels"] for row in s.NOISE if row["parameters"]==params]
    data.sd=data.initial_sd*np.asarray(levels)[data.block]
    if int(held.sum())!=rec["held"] or not np.array_equal(data.names,base.names):
        raise ArithmeticError("held exposure mismatch")
    meta=dict(ids=np.flatnonzero(held).tolist(),cycle=base.cycle[held].astype(int).tolist(),
              night=base.night[held].astype(int).tolist(),band=base.filter[held].tolist())
    return data,held,fits.variant(setting,shape),meta


def residual(data,held,params,theta,k2):
    fit=dict(theta=np.asarray(theta),k2=k2)
    pred=fits.predict(data,held,fit,params)
    res=(data.y[held]-pred)/data.sd[held]
    if not np.isfinite(res).all():
        raise ValueError("nonfinite held prediction")
    return res


def observe(g,rec,points):
    data,held,params,meta=instrument(g,rec)
    res={}
    for pair,z in points.items():
        shifts=[rec["theta"][8],z["delay"],delay(z["k1"],z["k2"],-5.e-5),
                delay(z["k1"],z["k2"],5.e-5),0.,-z["delay"]]
        for name,offset in zip(OFFSETS,shifts,strict=True):
            th=rec["theta"].copy()
            th[8]=offset
            v=residual(data,held,params,th,z["k2"])
            if pair=="original" and name=="fit" and abs(v@v-rec["loss"])>1.e-5:
                raise ArithmeticError("held loss drift")
            res[pair+"/"+name]=v.tolist()
    return dict(meta=meta,res=res)


def trial(index):
    rec=s.RECORDS[index]
    points=solutions(rec)
    row=dict(name=rec["name"],fold=rec["fold"],points=points,delay_fit=rec["theta"][8],
             mimic=equivalent(points["frozen"]["delay"]-points["transport"]["delay"]))
    if rec["fold"]!="all":
        g=fits.model()
        with patch.object(g.orbit,"forecast",side_effect=AssertionError("forecast leakage")):
            row.update(observe(g,rec,points))
    return row


def join(rows):
    if sorted(r["fold"] for r in rows)!=[0,1,2,3]:
        raise ArithmeticError("folds")
    rows=sorted(rows,key=lambda r:r["fold"])
    def merge(key):
        return np.concatenate([r["meta"][key] for r in rows])
    ids=merge("ids")
    cycle=merge("cycle")
    if len(set(ids))!=len(ids) or len(ids)!=(691 if rows[0]["name"].startswith("inclusive/") else 690):
        raise ArithmeticError("duplicate or incomplete sample")
    if not all(all(z%4==r["fold"] for z in r["meta"]["cycle"]) for r in rows):
        raise ArithmeticError("training cycle in held record")
    if not rows[0]["name"].startswith("inclusive/") and sum(cycle%4==0)!=157:
        raise ArithmeticError("lost earlier split")
    res={k:np.concatenate([r["res"][k] for r in rows]) for k in rows[0]["res"]}
    return cycle,merge("night"),merge("band"),res


def paired(sample,left,right):
    cycle,night,band,res=sample
    x,y=res[left],res[right]
    delta=y**2-x**2
    z=common.paired(delta,cycle,night)
    z.pop("by_cycle")
    vals=np.array([z["total"],*z["delete_night"].values(),*z["quantiles"]])
    return dict(**z,direction=1 if all(vals>0) else -1 if all(vals<0) else 0,
                by_filter={f:float(delta[band==f].sum()) for f in ("g","r")},
                by_fold=[float(delta[cycle%4==j].sum()) for j in range(4)],
                separation=float(np.linalg.norm(x-y)))


def comparison(rows):
    sample=join(rows)
    out={}
    for name in OFFSETS:
        for a,b in (("original","prompt"),("original","transport"),("original","frozen"),
                    ("prompt","transport"),("transport","frozen")):
            out[name+"/"+b+"-"+a]=paired(sample,a+"/"+name,b+"/"+name)
    for k in PAIRS:
        out[k+"/circular-fit"]=paired(sample,k+"/fit",k+"/circular")
        out[k+"/reversed-circular"]=paired(sample,k+"/circular",k+"/reversed")
    return out


def tests(name):
    stream=io.StringIO()
    run=unittest.TextTestRunner(stream=stream).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+"."+name))
    if not run.wasSuccessful():
        raise ValueError(stream.getvalue()[-1600:])
    return run.testsRun


def score():
    data,ids=collect("j0651-ratio-trials",GRID,lambda v:v["sources"]==SOURCE)
    n=tests("test_ratio")
    rows=[data[i,]["row"] for i in GRID["index"]]
    groups={name:comparison([r for r in rows if r["name"]==name and r["fold"]!="all"])
            for name in sorted(set(r["name"] for r in rows))}
    if len(groups)!=20:
        raise ArithmeticError("photometry grid")
    decisions={k:dict(Counter(str(row[k]["direction"]) for row in groups.values()))
               for k in next(iter(groups.values()))}
    for r in rows:
        r.pop("meta",None)
        r.pop("res",None)
    return dict(sources=SOURCE,inputs=ids,css=control(),tests=n,groups=groups,
                decisions=decisions,rows=rows)


if __name__=="__main__":
    action,*args=sys.argv[1:]
    if action=="trials":
        i=int(args[0])
        evidence("reading",dict(parameters=dict(index=i),sources=SOURCE,row=trial(i)))
    elif action=="score":
        evidence("summary",score())
    verdict("diagnostic")
