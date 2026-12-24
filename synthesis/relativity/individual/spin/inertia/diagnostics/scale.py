"""Separate an unobservable common velocity scale from changes in the mass ratio."""
from collections import Counter
import io
import json
import sys
import unittest
from unittest.mock import patch

import numpy as np

from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from ....photometry import fits
from . import optical as o
from .optical import F,h,t,U

HERE=t.HERE
SOURCE=dict(optical=o.SOURCE,photometry=fits.INPUTS,files={k:sha(HERE/k) for k in
            ("scale.py","scale.md","test_scale.py","noise.jsonl","optical.json")})
RECORDS=[r for r in o.RECORDS if r["speed"]=="free"]
OPTICS={(r["name"],r["fold"]):r for r in json.loads((HERE/"optical.json").read_bytes())["rows"]
        if r["speed"]=="free"}
ARCHIVE=json.loads((HERE/"geometry.json").read_bytes())
NOISE=[json.loads(line) for line in (HERE/"noise.jsonl").read_text().splitlines()]
NOISE_IDS=[r["id"] for r in NOISE]
GRID=dict(index=list(range(100)))
STEP=65/64
BANDS=dict(survey=(F(h.a.p.L),F(h.a.p.H)),eclipses2=h.band("eclipses",2))


def cut(x,lo,hi,power):
    if power not in (1,3,5) or min(x,lo)<=0 or lo>hi:
        raise ValueError("positive power interval")
    return (F(lo)/F(x))**(15//power),(F(hi)/F(x))**(15//power)


def intersection(cuts):
    left=max(cuts,key=lambda k:cuts[k][0])
    right=min(cuts,key=lambda k:cuts[k][1])
    a,b=cuts[left][0],cuts[right][1]
    return dict(lower=left,upper=right,scale=[float(x)**(1/15) for x in (a,b)],
                status="excluded" if a>b else "contact" if a==b else "overlap")


def allowed(row,box,law,clock,release):
    limits=h.box(box,2)
    x,y,a,b,i=row["state"]
    cuts={"K1":cut(row["k1"],limits[5].low,limits[5].high,1),
          "K2":cut(row["k2"],220,500,1)}
    if release!="speed_only":
        if not limits[4].contains(F(i)):
            return dict(status="inclination")
        for idx,(key,v) in enumerate(zip(("M1","M2","R1","R2"),(x,y,a,b))):
            if key!=release:
                cuts[key]=cut(v,limits[idx].low,limits[idx].high,3 if idx<2 else 1)
    lo,hi=(F(n,U) for n in row["cases"]["5"][law]["interval96"])
    L,H=BANDS[clock]
    outer=intersection(dict(cuts,clock=((L/hi)**3,(H/lo)**3)))
    if outer["status"]=="excluded":
        return outer
    inner=intersection(dict(cuts,clock=((L/lo)**3,(H/hi)**3)))
    if inner["status"]=="excluded":
        return dict(outer,status="rounding")
    s=float(sum(inner["scale"])/2)
    return dict(inner,k1=s*row["k1"],k2=s*row["k2"],signed=-float(lo)*s**5)


def check_power(rec,row):
    first,second=row["k1"],row["k2"]
    if (first,second)!=(rec["theta"][9],rec["k2"]):
        raise ValueError("velocity pairing")
    errors=[]
    for s in (63/64,STEP,2):
        args=(s*first,s*second,*rec["theta"][:3])
        state=h.r.b.geometry(*args)
        speed=o.speed(*args)
        for k,p in enumerate((3,3,1,1,0)):
            errors.append(abs(state[k]-row["state"][k]*s**p))
        for law,power in (("prompt",1),("frozen",t.direct(state,[1,1])),
                          ("transport",t.direct(state,[.05,.05]))):
            mag=speed["G"]*power/(1-.95*speed["feedback"])
            errors.append(abs(mag/s**5+row["cases"]["5"][law]["signed"]))
    if not np.isfinite(errors).all() or max(errors)>1.e-9:
        raise ValueError("broken scaling")
    return float(max(errors))


def flux(g,rec):
    setting,radius,shape=rec["name"].split("/")
    fold=rec["fold"]
    data,held=fits.instrument(g,g.Photometry(fits.DATA),setting,fold,int(radius))
    params=dict(setting=setting,fold=fold,radius=int(radius))
    levels,=[row["levels"] for row in NOISE if row["parameters"]==params]
    data.sd=data.initial_sd*np.asarray(levels)[data.block]
    if int(held.sum())!=rec["held"]:
        raise ArithmeticError("held exposure count")
    result={}
    for key,u,v in (("original",1,1),("both",STEP,STEP),("double",2,2),
                    ("primary",STEP,1),("secondary",1,STEP)):
        theta=np.array(rec["theta"])
        theta[9]*=u
        fit=dict(theta=theta,k2=rec["k2"]*v)
        pred=fits.predict(data,held,fit,fits.variant(setting,shape))
        if key=="original":
            baseline=pred
        loss=float(np.sum(((data.y[held]-pred)/data.sd[held])**2))
        shift=float(np.max(abs(pred-baseline)))
        if not np.isfinite([loss,shift]).all():
            raise ArithmeticError("nonfinite prediction")
        if u==v and (abs(loss-rec["loss"])>1.e-5 or shift>1.e-8):
            raise ArithmeticError(f"{key} flux mismatch {loss} {rec['loss']} {shift}")
        result[key]=dict(loss=loss,delta=loss-rec["loss"],shift=shift,
                         prior=float(((theta[9]-616.9)/5)**2))
    return result


def trial(index):
    rec=RECORDS[index]
    row=OPTICS[rec["name"],rec["fold"]]
    result=dict(name=rec["name"],fold=rec["fold"],power_error=check_power(rec,row))
    if rec["fold"]!="all":
        g=fits.model()
        with patch.object(g.orbit,"forecast",side_effect=AssertionError("decay leakage")):
            result["flux"]=flux(g,rec)
    result["ranges"]={"/".join([box,law,clock,release]):allowed(row,box,law,clock,release)
                      for box in h.BOXES for law in o.LAWS for clock in BANDS
                      for release in ("all","R2","speed_only")}
    return result


def score():
    data,ids=collect("j0651-scale-trials",GRID,lambda v:v["sources"]==SOURCE)
    log=io.StringIO()
    run=unittest.TextTestRunner(stream=log).run(unittest.defaultTestLoader.loadTestsFromName(
         __package__+".test_scale"))
    if not run.wasSuccessful():
        raise ValueError(log.getvalue()[-1600:])
    rows=[data[i,]["row"] for i in GRID["index"]]
    held=[v["flux"] for v in rows if "flux" in v]
    if len(held)!=80 or len({(v["name"],v["fold"]) for v in rows})!=100:
        raise ArithmeticError("coverage")
    groups={}
    for r in rows:
        stage="full" if r["fold"]=="all" else "fold"
        key=stage+"/"+r["name"].split("/",1)[1]
        totals=groups.setdefault(key,{})
        for k,c in r["ranges"].items():
            totals.setdefault(k,Counter())[c["status"]]+=1
    summary={k:dict(max_abs_shift=max(v[k]["shift"] for v in held),
                    max_abs_delta=max(abs(v[k]["delta"]) for v in held),
                    nonzero=sum(v[k]["shift"]>1.e-8 for v in held)) for k in held[0]}
    return dict(inputs=ids,sources=SOURCE,tests=run.testsRun,flux=summary,groups=groups,
                max_error=max(v["power_error"] for v in rows),rows=rows)


if __name__=="__main__":
    action,*args=sys.argv[1:]
    if action=="score":
        evidence("summary",score())
    elif action=="trials":
        i=int(args[0])
        evidence("reading",dict(parameters=dict(index=i),sources=SOURCE,row=trial(i)))
    verdict("diagnostic")
