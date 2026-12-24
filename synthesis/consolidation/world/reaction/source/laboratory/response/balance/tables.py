"""An independent reduction of the 54 period rows, with timestamp and graph checks."""
import csv
from pathlib import Path
import sys
import unittest

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import tu

HERE = Path(__file__).parent
FILES = ("tu.py","test_tu.py","periods.csv","symbols.csv","tables.md","tables.py",
         "test_tables.py","tu_results.json")
SOURCES = {k:sha(HERE/k) for k in FILES}
GROUP = {"I":(0,20,1.682275),"Iempty":(20,28,.000030),
         "IIempty":(28,40,.000272),"II":(40,54,1.673407)}
GRID = dict(part=["tests","previous",*GROUP])
AXES = {
    "I": ((361.386719,555.398438,66),(638.488281,683.785156,532.50,532.59),
          (695.632812,740.863281,535.74,535.83)),
    "Iempty": ((363.214844,547.675781,24),(526.632812,608.492188,535.164,535.172)),
    "II": ((364.0625,555.476562,42),(254.625,291.308594,532.8,532.84),
           (316.105469,352.789062,536.04,536.08)),
    "IIempty": ((354.960938,544.949219,36),(150.210938,236.488281,535.235,535.255))}


def data(k):
    first,last,_ = GROUP[k]
    with (HERE/"periods.csv").open() as f:
        rows = list(csv.DictReader(f))[first:last]
    time = np.array([float(r["time_day"]) for r in rows])
    period = np.array([float(r["period_s"]) for r in rows])
    near = np.array([r["setting"]=="Near" for r in rows])
    return time,period,near,[r["date"] for r in rows]


def drawing(k):
    time,period,near,dates = data(k)
    with (HERE/"symbols.csv").open() as f:
        pts = [(float(r["x1"])+float(r["x2"]),float(r["y1"])+float(r["y2"]),
                r["shape"]=="circle") for r in csv.DictReader(f) if r["group"]==k]
    axes = AXES[k]
    x0,x1,last = axes[0]
    assert len(pts)==len(time)
    rows = []
    for i,(x,y,is_near) in enumerate(sorted(pts)):
        a,b,v,w = axes[1 if is_near or len(axes)==2 else 2]
        t = last*(x/2-x0)/(x1-x0)
        p = v+(792-y/2-a)*(w-v)/(b-a)
        rows.append(dict(date=dates[i],period=p,day=t,near=is_near,
                         conflict=bool(is_near!=near[i]),dp=p-period[i],dt=t-time[i]))
    return dict(rows=rows,time_error=max(abs(q["dt"]) for q in rows),
                period_error=max(abs(q["dp"]) for q in rows),
                conflicts=sum(q["conflict"] for q in rows))


def omega(p):
    return (2000*np.pi/p)**2


def matrix(time,near,drop=None):
    idx = np.arange(len(time))
    valid = idx!=drop if drop is not None else np.ones(len(time),bool)
    rows = []
    for i in idx[valid]:
        others = idx[valid&(near!=near[i])]
        before,after = others[others<i],others[others>i]
        if len(before) and len(after):
            a,b = before[-1],after[0]
            row = np.zeros(len(time))
            row[i] = time[b]-time[a]
            row[a] = time[i]-time[b]
            row[b] = time[a]-time[i]
            rows.append(row/(row[i] if near[i] else -row[i]))
    return np.array(rows)


def enclose(t,p,near,extra):
    d = .000005+extra/86400
    low,high = omega(p+.000005),omega(p-.000005)
    h = t[2:]-t[:-2]
    # The upper neighbour's weight increases with the centre time and
    # decreases with either neighbour's time.
    ends = [(t[1:-1]-t[:-2]+s*2*d)/h for s in (-1,1)]
    assert np.all(ends[0]>0) and np.all(ends[1]<1)
    def mix(y,w):
        return y[:-2]*(1-w)+y[2:]*w
    left = np.minimum(*(mix(low,w) for w in ends))
    right = np.maximum(*(mix(high,w) for w in ends))
    a = low[1:-1]-right
    b = high[1:-1]-left
    return [float(np.mean(np.where(near[1:-1],a,-b)))-1.e-11,
            float(np.mean(np.where(near[1:-1],b,-a)))+1.e-11]


def run(k):
    if k in ("tests","previous"):
        name = "test_tables" if k=="tests" else "test_tu"
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+"."+name)
        z = unittest.TextTestRunner().run(suite)
        return dict(ok=z.wasSuccessful(),tests=z.testsRun)
    time,p,near,dates = data(k)
    target = GROUP[k][2]
    draw = drawing(k)
    a = matrix(time,near)
    y = omega(p)
    val = float((a@y).mean())
    mean = a.mean(axis=0)
    changes = []
    for i,date in enumerate(dates):
        delta = (target-val)/mean[i]
        required = 2000*np.pi/np.sqrt(y[i]+delta)
        clean = matrix(time,near,i)@y
        same = np.flatnonzero(near==near[i])
        trend = None
        if same[0]<i<same[-1]:
            j,l = i-2,i+2
            trend = float(p[i]-np.interp(time[i],time[[j,l]],p[[j,l]]))
        changes.append(dict(date=date,offset_to_target=float(required-p[i]),trend=trend,
                            leave_out=float(clean.mean()),scatter=float(clean.std(ddof=1))))
    label_near = np.array([r["near"] for r in draw["rows"]])
    plot = float((matrix(time,label_near)@y).mean())
    return dict(mean=val,figure_sign=plot,draw=draw,changes=changes,half_digit=enclose(time,p,near,0),
                time=enclose(time,p,near,10.),target=target,delta=val-target,
                literal=float((matrix(time,np.arange(len(y))%2==0)@y).mean()),
                deviation=float((a@y).std(ddof=1)/np.sqrt(len(y)/2)),
                equal=float((matrix(np.arange(len(y)),near)@y).mean()),
                separate=float(np.mean(y[near])-np.mean(y[~near])),
                median=float(np.median(a@y)),weights=mean.tolist())


def compare():
    parents,ids = collect("world-periods-run",GRID,lambda q:q["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in parents.items()}
    tests = {k:rows.pop(k) for k in ("tests","previous")}
    flags = [k for k,q in tests.items() if not q["ok"]]
    result = {}
    for i,k in enumerate(("I","II")):
        loaded,empty = rows[k],rows[k+"empty"]
        v = tu.TU[i]
        report = {name:loaded[name]-empty[name] for name in
                  ("mean","figure_sign","literal","equal","median","separate")}
        for name in ("time","half_digit"):
            report[name] = [loaded[name][j]-empty[name][1-j] for j in (0,1)]
        report.update(table=v["difference"],stat=v["statistical"],residual=report["mean"]-v["difference"])
        if abs(report["mean"]-tu.periods()["estimates"][i]["contrast"])>1.e-11:
            flags.append(k+"/replay")
        result[k] = report
    return dict(inputs=ids,sources=SOURCES,flags=flags,tests=tests,groups=rows,results=result)


if __name__=="__main__":
    if len(sys.argv)>1:
        k = sys.argv[1]
        z = run(k)
        evidence("reading",dict(parameters=dict(part=k),sources=SOURCES,row=z))
        verdict("gap" if not z.get("ok",True) else "diagnostic")
    else:
        z = compare()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
