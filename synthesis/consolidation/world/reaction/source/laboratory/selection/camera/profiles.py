"""Two camera ports and a controlled change of the spectrum driving them."""
import csv
from itertools import product
import json
from math import exp, log, pi, sqrt
from pathlib import Path
import sys
import unittest
import numpy as np
from scipy.optimize import least_squares

from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from .. import count

HERE = Path(__file__).parent
FILES = ("protocol.md","test_profiles.py","profiles.py","figure36.csv","figure37.csv","overprint.json")
SOURCES = {k:sha(HERE/k) for k in FILES}|{k:sha(HERE.parent/k) for k in
            ("count_results.json","refine_results.json","figure35.json")}
CAL = json.loads((HERE.parent/"count_results.json").read_bytes())["observations"]["30"]
C = CAL["contrast"]["value"]
TE = 2.6
K = count.q.phase.K/2
SIGMA = {"low":.16,"nominal":.20,"high":.24,
         "timing":1.e9/(30*K*CAL["time"]["value"]),
         "pulse":json.loads((HERE.parent/"refine_results.json").read_bytes())["results"]["2-30"]["width"]}
MODES = ("free","common",*SIGMA)
FOLDS = ("all",*(str(i) for i in range(8)))
GRID = dict(part=["tests","light",*(f"{mode}_{zero}_{fold}" for mode,zero,fold in
             product(MODES,(0,35),FOLDS) if mode in SIGMA or zero==0)])


def traces():
    groups = [[] for _ in range(4)]
    with (HERE/"figure36.csv").open() as f:
        for color,x,y in csv.reader(f):
            assert color in ("red","blue")
            z = (float(x)-1.4345*1.15211-44.533715)*3/(172.782452-44.533715)-1.5
            top = float(y)<121.587461
            g = (0 if color=="red" else 2)+(0 if top else 1)
            groups[g].append((z,(121.587461 if top else 226.886858)-float(y)))
    return [np.array(sorted(set(r))).T for r in groups]


def slope(shift,zero):
    return abs(shift-zero)*30*K*1.e-9


def apparent(sigma,blur,shift,zero):
    width = np.hypot(sigma*TE,blur)
    f = (sigma*TE/width)**2
    a = slope(shift,zero)
    return width,2*pi*TE/(a*f),C*exp(-.5*(sigma*a)**2*(1-f))


def infer(red):
    s,wavelength,visibility = red
    if not 0<visibility<=C:
        return None
    f = 1/(1+2*log(C/visibility)/(2*pi*s/wavelength)**2)
    sig,blur = s*sqrt(f)/TE,s*sqrt(1-f)
    delay = 2*pi*TE/(wavelength*f*30*K*1.e-9)-50.
    return dict(sigma=sig,blur=blur,delay=delay,blue=list(apparent(sig,blur,100.,delay)))


def image(x,b,g,mu,w,period,vis,theta,sign):
    u = x-mu
    return b+g*np.exp(-.5*(u/w)**2)*(1+sign*vis*np.cos(2*pi*u/period+theta))


def fit(mode,zero,fold):
    rec = traces()
    train = [np.ones(len(x),bool) if fold=="all" else np.clip(((x+2)*2).astype(int),0,7)!=int(fold)
             for x,y in rec]
    base = [5.,75.,0.]*4
    low = [-25.,5.,-.4]*4
    high = [35.,140.,.4]*4
    def loss(p,which,pred):
        return np.concatenate([(pred(p,i)-rec[i][1])[train[i]] for i in which])
    def plain(p,i):
        return image(rec[i][0],*p[(i-2)*3:(i-1)*3],p[-1],1.,0.,0.,1)
    blue = least_squares(loss,base[:6]+[.6],bounds=(low[:6]+[.25],high[:6]+[1.2]),
                         args=((2,3),plain)).x
    if mode in SIGMA:
        sig = SIGMA[mode]
        blur = sqrt(max(0.,blue[-1]**2-(sig*TE)**2))
        red,other = (apparent(sig,blur,t,zero) for t in (-50.,100.))
        def unpack(p):
            return red,other,p[-2],p[-1]
        lower,upper = low+[-7.,-7.],high+[7.,7.]
        seeds = [base[:6]+blue[:6].tolist()+[a,b] for a,b in
                 ((3.,0.),(3.,3.),(-3.,-1.6),(-3.,1.6))]
    else:
        def unpack(p):
            wr,period,vis,theta = p[12:16]
            return (wr,period,vis),(p[-1] if mode=="free" else wr,1.,0.),theta,0.
        lower,upper = low+[.25,.8,0.,-7.],high+[1.2,3.,.99,7.]
        if mode=="free":
            lower += [.25]
            upper += [1.2]
        seeds = [base[:6]+blue[:6].tolist()+[.6,l,.32,t]+([blue[-1]] if mode=="free" else [])
                 for l,t in product((1.1,1.5,2.4),(-3.,3.))]
    def pred(p,i):
        r,b,a,c = unpack(p)
        return image(rec[i][0],*p[3*i:3*i+3],*(r if i<2 else b),a if i<2 else c,(-1)**i)
    opt = min((least_squares(loss,s,bounds=(lower,upper),args=(range(4),pred),max_nfev=260)
               for s in seeds),key=lambda x:x.cost)
    r,b,t,u = unpack(opt.x)
    def report(i):
        x,y = rec[i]
        est = pred(opt.x,i)
        diff = est-y
        result = dict(held=int(sum(~train[i])),held_sq=float(diff[~train[i]]@diff[~train[i]]),
                      rms=float(np.sqrt(np.mean(diff**2))))
        if fold=="all":
            result.update(x_mm=x.tolist(),signal=y.tolist(),prediction=est.tolist(),residual=diff.tolist())
        return result
    return dict(converged=bool(opt.success),red=list(r),blue=list(b),width_from_blue=blue[-1],
                blur=blur if mode in SIGMA else None,
                incompatible_central_width=bool(mode in SIGMA and SIGMA[mode]*TE>blue[-1]),
                phase=[t,u],fitted=opt.x.tolist(),rms=float(np.sqrt(2*opt.cost/len(opt.fun))),
                wavelength_pull=(r[1]-1.5)/.1,profiles=[report(i) for i in range(4)])


def spectrum():
    x,y,a,b = np.loadtxt(HERE/"figure37.csv",delimiter=",",skiprows=1).T
    return np.column_stack(((x-97.789897)*.6/(304.400536-97.789897),
                            (y-30.041631)/(174.325779-30.041631),(b-a)/2/(174.325779-30.041631)))


def inverse(x,y,law):
    return sqrt(max(0.,-2*log(y) if law=="gauss" else y**-2-1))/abs(x)


def fraction(x,s,law):
    return exp(-.5*(s*x)**2) if law=="gauss" else 1/sqrt(1+(s*x)**2)


def light():
    rec = spectrum()
    x,y,w = rec.T
    result = dict(data=rec.tolist(),unchanged=((1-y)/w).tolist(),constant_lower=float(max(y-2*w)),
                  constant_upper=float(min(y+2*w)))
    for law in ("gauss","radial"):
        scale = inverse(x[-1],y[-1],law)
        pred = np.array([fraction(a,scale,law) for a in x])
        bounds = [[inverse(a,b+2*c,law),inverse(a,b-2*c,law)] for a,b,c in rec if abs(a)>1.e-6]
        result[law] = dict(scale=scale,pred=pred.tolist(),pulls=((pred-y)/w).tolist(),
                           intervals=bounds,common=[max(p[0] for p in bounds),min(p[1] for p in bounds)],
                           positive_only=[max(p[0] for p in bounds[1:]),min(p[1] for p in bounds[1:])])
    return result


def run(k):
    if k=="tests":
        s = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_profiles")
        x = unittest.TextTestRunner().run(s)
        return dict(ok=x.wasSuccessful(),tests=x.testsRun)
    if k=="light":
        return light()
    mode,zero,fold = k.split("_")
    return fit(mode,-int(zero)*.1,fold)


def score():
    data,ids = collect("world-camera-profiles-run",GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    tests,spectrum = rows.pop("tests"),rows.pop("light")
    flags = [] if tests["ok"] else ["tests"]
    out = {}
    prior = json.loads((HERE/"overprint.json").read_bytes())
    for k,r in rows.items():
        if not r["converged"]:
            flags.append(k)
        if not k.endswith("_all"):
            continue
        label = k[:-4]
        folds = [rows[label+"_"+i] for i in FOLDS[1:]]
        validation = [p for f in folds for p in f["profiles"]]
        assert sum(p["held"] for p in validation)==sum(len(p["signal"]) for p in r["profiles"])
        out[label] = r|dict(deleted_rms=sqrt(sum(p["held_sq"] for p in validation)/sum(p["held"] for p in validation)),
                             original_red=prior["profiles"][label]["red"],inverse=infer(r["red"]),
                             deleted_inverse=[infer(f["red"]) for f in folds],
                             deleted_red=[f["red"] for f in folds],deleted_blue=[f["blue"] for f in folds])
    return dict(inputs=ids,sources=SOURCES,grid=GRID,flags=flags,tests=tests,spectrum=spectrum,
                points=[len(x) for x,y in traces()],sigma=SIGMA,profiles=out)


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
