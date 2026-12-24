"""Cross-predict the opposite 30-recoil image and integrate its light over the scan."""
from functools import lru_cache
from itertools import product
from math import exp,pi,sqrt
import json
import sys
import unittest

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import f
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from ... import profiles as im
from . import order as o

HERE = o.HERE
FILES = ("ports.py","test_ports.py","ports.md")
SOURCES = o.SOURCES|im.SOURCES|{name:sha(HERE/name) for name in FILES}|{
    "profiles_results.json":sha(im.HERE/"profiles_results.json"),
    "sequence_protocol.md":sha(HERE/"protocol.md"),"shots_protocol.md":sha(HERE.parent/"protocol.md")}
OLD = json.loads((im.HERE/"profiles_results.json").read_bytes())
assert OLD["sources"]==im.SOURCES
PULSE = json.loads((im.HERE.parent/"refine_results.json").read_bytes())["results"]["2-30"]
SCAN = {q["delay"]:q["box"] for q in o.OLD["scans"]["30"]}
RED,GREY,M = SCAN[-50],SCAN[100],20
CASES = ("free",*(name+tag for name,tag in product((*im.SIGMA,"full"),("0","35"))))
LABELS = ("upper","lower","joint")
GRID = dict(part=["tests",*(k+"_"+j for k,j in product(CASES,im.FOLDS))])


def data():
    x = im.traces()
    assert [r.shape[1] for r in x]==OLD["points"]==[45,44,44,42]
    return x


def carrier(case,w):
    name = case.rstrip("035")
    v = im.SIGMA["pulse" if name=="full" else name]
    blur = sqrt(max(0.,w*w-(im.TE*v)**2))
    zero = -3.5 if case.endswith("35") else 0.
    width,period,vis = im.apparent(v,blur,-50.,zero)
    return float(width),period,vis*(PULSE["contrast"]/im.C if name=="full" else 1.)


def span(c,gain):
    def gain_at(p):
        return gain*p/(1.+(gain-1.)*p)
    return gain_at(.5+c/2)-gain_at(.5-c/2)


def extreme(c):
    return float(f.sf((max(0.,RED-c*sqrt(2*M/(M-1)))/GREY)**2,M-1,M-1))


def required(alpha):
    return float(max(0.,RED-GREY*sqrt(f.isf(alpha,M-1,M-1)))/sqrt(2*M/(M-1)))


@lru_cache(maxsize=2)
def nodes(n):
    return np.polynomial.legendre.leggauss(n)


def integral(width,period,vis,cut,shift,grid):
    if cut is None:
        return float(vis*exp(-.5*(2*pi*width/period)**2))
    x,w = nodes(grid)
    u = cut*x-shift
    a = w*np.exp(-.5*(u/width)**2)
    return float(vis*abs(a@np.exp((2j*pi/period)*u))/a.sum())


def amplitudes(shape,shift,gain):
    result = {}
    for cut in (None,.75,1.,1.5,2.,3.):
        for label,offset in (("tracked",0.),("fixed",shift)):
            if cut is None and label=="fixed":
                continue
            c = integral(*shape,cut,offset,128)
            value = span(c,gain)
            result["all" if cut is None else label+"/"+str(cut)] = dict(
                equal=c,calibrated=value,tail=extreme(value),
                refinement=abs(c-integral(*shape,cut,offset,64)))
    return result


def fit(rec,case,label,fold):
    selected = {"upper":(0,),"lower":(1,),"joint":(0,1)}[label]
    mask = [np.ones(len(x),bool) if fold=="all" else np.clip(((x+2)*2).astype(int),0,7)!=int(fold)
            for x,y in rec]
    def residual_blue(par):
        return np.concatenate([(im.image(x,*par[3*i:3*i+3],par[-1],1.,0.,0.,1)-y)[mask[i+2]]
                               for i,(x,y) in enumerate(rec[2:])])
    blue = least_squares(residual_blue,[5.,75.,0.]*2+[.6],
                    bounds=([-25.,5.,-.4]*2+[.25],[35.,140.,.4]*2+[1.2]))
    calib = blue.x
    shape = None if case=="free" else carrier(case,calib[-1])
    def unpack(par):
        return par[:3],par[3:] if shape is None else shape
    def predict(i,par,sign):
        (ratio,shift,angle),(width,period,vis) = unpack(par)
        base,g,mu = calib[3*i:3*i+3]
        return im.image(rec[i][0],base,g*ratio,mu+shift,width,period,vis,angle,sign)
    def loss(par):
        return np.concatenate([(predict(i,par,(-1)**i)-rec[i][1])[mask[i]] for i in selected])
    limits = ([.12,-.45,-4*pi],[2.5,.45,4*pi])
    seeds = [[1.,0.,u] for u in (-2.9,-1.5,0.,1.5,2.9)]
    if shape is None:
        limits = (limits[0]+[.25,.8,0.],limits[1]+[1.2,3.,1.])
        seeds = [q+[.58,w,.4] for q,w in product(seeds,(1.1,1.55,2.3))]
    options = [least_squares(loss,x,bounds=limits,max_nfev=350) for x in seeds]
    best = min(options,key=lambda r:r.cost)
    (ratio,shift,theta),model = unpack(best.x)
    def test(sign):
        items = [i for i in (0,1) if i not in selected] if label!="joint" else [0,1]
        pred = np.concatenate([predict(i,best.x,sign*(-1)**i) for i in items])
        truth = np.concatenate([rec[i][1] for i in items])
        y = pred-truth
        row = dict(n=len(y),sq=float(y@y),rms=float(np.mean(y**2)**.5),mean=float(y.mean()))
        if fold=="all":
            row.update(predicted=pred.tolist(),residual=y.tolist())
        return row
    return dict(model=list(map(float,model)),blue=calib.tolist(),ratio=float(ratio),shift=float(shift),
                theta=float(theta),fit_norm=float(np.linalg.norm(best.fun)),ok=bool(blue.success and best.success),
                boundary=best.active_mask.tolist(),incompatible=bool(shape and shape[0]>calib[-1]+1.e-7),
                test={k:test(s) for k,s in (("opposite",1),("same",-1),("smooth",0)) if label!="joint" or s==1},
                amplitudes=amplitudes(model,shift,calib[1]/calib[4]))


def run(k):
    if k=="tests":
        group = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_ports")
        tests = unittest.TextTestRunner().run(group)
        return dict(ok=tests.wasSuccessful(),tests=tests.testsRun)
    case,fold = k.split("_")
    rec = data()
    return {j:fit(rec,case,j,fold) for j in LABELS}


def summarize(rows):
    by_donor = {}
    for label in LABELS:
        training = [r[label] for r in rows]
        primary = training[0]
        def band(nums):
            z = list(nums)
            return [min(z),max(z)]
        by_donor[label] = dict(primary=primary,
             amplitude_bounds={k:band(row["amplitudes"][k]["calibrated"] for row in training)
                               for k in primary["amplitudes"]},
             errors={k:band(row["test"][k]["rms"] for row in training) for k in primary["test"]},
             boundary_fits=sum(any(row["boundary"]) for row in training),
             deleted_shapes=[r["model"] for r in training[1:]])
    pooled = {}
    for key in ("opposite","same","smooth"):
        values = []
        for result in rows:
            a,b = [result[j]["test"][key] for j in ("upper","lower")]
            assert a["n"]+b["n"]==89
            values.append(sqrt((a["sq"]+b["sq"])/89))
        pooled[key] = dict(rms=values[0],folds=values[1:])
    return dict(fits=by_donor,pooled=pooled)


def compare():
    data,digests = collect("world-trial-ports-run",GRID,lambda q:q["sources"]==SOURCES)
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] else ["tests"]
    results = {}
    change = 0.
    for case in CASES:
        items = [data[case+"_"+fold,]["row"] for fold in im.FOLDS]
        for j,q in zip(im.FOLDS,items):
            for donor,r in q.items():
                if not r["ok"]:
                    flags.append(case+"/"+j+"/"+donor)
                change = max(change,max(x["refinement"] for x in r["amplitudes"].values()))
        results[case] = summarize(items)
    if change>1.e-9:
        flags.append("integration")
    previous = {name:dict(centre=amplitudes(q["red"],0.,1.),
                         deletions=[integral(*s,None,0.,128) for s in q["deleted_red"]])
                for name,q in OLD["profiles"].items()}
    return dict(inputs=digests,sources=SOURCES,flags=flags,tests=tests,refine=change,red=RED,grey=GREY,
                lower95=required(.05),lower99=required(.01),previous=previous,results=results)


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
