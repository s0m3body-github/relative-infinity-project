"""Independent single-fountain controls for velocity-dependent transfer."""
import json
from itertools import product
from math import exp, pi, sqrt
from pathlib import Path
import sys
import unittest

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import pulse as q

HERE = Path(__file__).parent
FILES = ("count.py","test_count.py","count.md","figure35.json","pulse_results.json","pulse.py","bounds.py")
SOURCES = {k:sha(HERE/k) for k in FILES}|{"phase.py":sha(q.phase.HERE/"phase.py")}
DATA = json.loads((HERE/"figure35.json").read_bytes())
ORDERS = (2,16,30,60,90)
WIDTHS = (.25,.5,1,2,4,8)
GRID = dict(part=["tests",*(f"{w}-{n}-{r}" for w,n,r in product(WIDTHS,ORDERS,q.RES))])


def interpolate(x,a,b,c,d):
    assert a<=x<=c
    return b+(d-b)*(x-a)/(c-a)


def compare(y,p):
    d = y-p["value"]
    return dict(predicted=y,residual=d,pull=d/(p["high"]-p["value"] if d>0 else p["value"]-p["low"]))


def point(y,lo,hi,ref=None):
    assert lo<y<hi
    out = dict(value=y,low=lo,high=hi)
    if ref is not None:
        out.update(reference=ref,**compare(ref,out))
    return out


def measurements():
    z,o = DATA["contrast_zero_one"]
    a,b = DATA["count_one_tenth"]
    s,t = DATA["count_scale_translation"]
    u,v,f = DATA["time_zero_thirty_scale"]
    def number(x):
        return 10**(-(x-a)/(b-a))
    def time(x):
        return 30*(x-u)/(v-u)
    result = {}
    for n in ORDERS:
        k = str(n)
        c = point(*[(x-z)/(o-z) for x in DATA["contrast_center_lo_hi"][k]])
        x,y,top,bottom,*segment = DATA["count_x_marker_top_bottom_curve_segment"][k]
        count = point(number((y-t)/s),number(bottom),number(top),number(interpolate(x,*segment)))
        r = dict(count=count,contrast=c)
        if k in DATA["time_x_marker_scale_lo_hi_curve_segment"]:
            x,y,g,lo,hi,*segment = DATA["time_x_marker_scale_lo_hi_curve_segment"][k]
            r["time"] = point(time(y*g/f),time(lo),time(hi),time(interpolate(x,*segment)))
            mean,se = DATA["output_width_mm_s"]
            r["time"]["imaging_us"] = [1.e9/(n*q.phase.K/2*w) for w in (mean+se,mean,mean-se)]
        result[n] = r
    return result


def exclusion(r,n,errors,life,floating):
    c0,c = r[2]["contrast"],r[n]["contrast"]
    n0,n1 = r[2]["count"],r[n]["count"]
    def edge(y,sign,extra):
        return y["value"]+errors*(y["high" if sign>0 else "low"]-y["value"])+sign*extra
    initial = edge(n0,1,.005*n0["value"]) if floating else 1.
    final = edge(n1,-1,.005*n1["value"])
    keep = exp(-(n-2)/life) if life else 1.
    d0 = initial*(1-edge(c0,-1,.001))
    d1 = final*(1-edge(c,1,.001))
    return dict(max_initial=d0,minimum_final=d1,difference=d1-d0*keep,
                min_extra_loss=max(0.,(d1-d0*keep)/final),loss_factor=keep,
                min_final_count=final,maximum_final_contrast=edge(c,1,.001))


def beam(width,n,res):
    edge = max(16,8*width)
    density,steps = {"lo":(16,q.RES["lo"][2]),"hi":(32,q.RES["hi"][2]),
                     "fine":(64,384),"pulse":(32,384),"velocity":(64,192)}[res]
    cells = int(edge*density)
    v = np.linspace(-edge,edge,cells+1)
    def P(area,us):
        return abs(q.pulse(v*.001,area,us,steps)[1])**2
    g = np.exp(-.5*(v/width)**2)
    g[[0,-1]] *= .5
    g /= g.sum()
    selector,half,full = P(pi,300),P(pi/2,30),P(pi,60)
    start = g*selector*full
    end = start*full**(n-2)
    fringe = end*4*half*(1-half)
    total = float(fringe.sum())
    rms = sqrt(float(end@v**2/end.sum()))
    sig = sqrt(float(fringe@v**2/total))
    x = n*q.phase.K/2*1.e-9
    lo,hi = 0.,2/(x*sig)
    def contrast(t):
        return float(fringe@np.cos(x*v*t)/total)
    assert contrast(hi)<exp(-.5)
    for _ in range(48):
        m = (lo+hi)/2
        if contrast(m)>exp(-.5):
            lo = m
        else:
            hi = m
    life,unc = DATA["emission_recoils"]
    return dict(order=n,incident_mm_s=width,selected=float(start.sum()),survival=float(end.sum()),
                coherent=total,contrast=total/float(end.sum()),width=rms,fringe_width=sig,
                time=(lo+hi)/2,curvature=1/(x*sig),
                number={str(L):float(end.sum()/start.sum())*exp(-(n-2)/L)
                        for L in (life-2*unc,life-unc,life,life+unc,life+2*unc)})


def flux(gain,err):
    return 4/(gain*err**2)


def budgets():
    archive = json.loads((HERE/"pulse_results.json").read_bytes())
    return {k:{n:dict(gain=b["gain"][n],raw_se=s,required=flux(b["gain"][n],s),
                   best_mrad_at_million=2/sqrt(b["gain"][n]))
               for n,s in DATA["stanford_2022_single_shot_rad"].items()} for k,b in archive["beams"].items()}


def run(part):
    if part=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_count")
        x = unittest.TextTestRunner().run(suite)
        return dict(ok=x.wasSuccessful(),tests=x.testsRun)
    w,n,res = part.split("-")
    return beam(float(w),int(n),res)


def score():
    data,ids = collect("world-pulse-count-run",GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    tests = rows.pop("tests")
    flags = [] if tests["ok"] else ["tests"]
    pts = measurements()
    exclusions = {f"{n}/{e}/{L}/{int(f)}":exclusion(pts,n,e,L,f) for n,e,L,f in
                  product(ORDERS[1:],(0,1,2),(0,75,95),(False,True))}
    max_change = {}
    direct = {}
    for n,w in product(ORDERS,WIDTHS):
        a,b = (rows[f"{w}-{n}-{r}"] for r in q.RES)
        for key in ("time","width","contrast","survival","curvature"):
            max_change[key] = max(max_change.get(key,0.),abs(a[key]-b[key]))
        max_change["count"] = max(max_change.get("count",0.),abs(a["number"]["75"]-b["number"]["75"]))
        target = pts[n]
        r = dict(contrast=compare(b["contrast"],target["contrast"]),
                 counts={k:compare(v,target["count"]) for k,v in b["number"].items()})
        if "time" in target:
            r.update(time=compare(b["time"],target["time"]),curvature=compare(b["curvature"],target["time"]))
        direct[f"{w}-{n}"] = b|dict(comparison=r)
    if max_change["time"]>.08 or max_change["count"]>.001:
        flags.append("resolution")
    return dict(inputs=ids,sources=SOURCES,grid=GRID,flags=flags,tests=tests,observations=pts,
                exclusions=exclusions,flux=budgets(),resolution=max_change,results=direct)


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
