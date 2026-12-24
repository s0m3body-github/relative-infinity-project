"""An arbitrary drift plus common acceleration increments constrained by the actual shots."""
from itertools import product
from math import sqrt,exp,expm1,log,pi
import json
import sys
import unittest

import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi,f
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import order as o

HERE = o.HERE
FILES = ("motion.py","test_motion.py","motion.md")
SOURCES = o.SOURCES|{name:sha(HERE/name) for name in FILES}|{name:sha(HERE.parent/name)
                     for name in ("range_results.json","refine_results.json")}
RANGE = json.loads((HERE.parent/"range_results.json").read_bytes())
CAMERA = json.loads((HERE.parent/"refine_results.json").read_bytes())
assert not RANGE["flags"] and not CAMERA["flags"]
BANDS = [group["orders"] for group in CAMERA["results"].values()]
P0 = {n:max([RANGE["overview"][n]["gain"][1]]+
            [group[n]["bands"]["adjusted"][1] for group in BANDS]) for n in ("60","90")}
LOW = [q["2"]["bands"] for q in BANDS]
KAPPA = max([RANGE["overview"]["2"]["gain_factor"][1]]+
            [max(q["high"][1],1./q["low"][0]) for q in LOW])
MOD = max([RANGE["overview"]["2"]["max_modulation"][1]]+
          [q["modulation"][1] for q in LOW])
CASES = {"maximum":("maximum/2","original"),"short":("short/8","original"),
         "level":("maximum/2","conditional")}
SCALES = ("0","0.02","0.04","0.08","0.16","0.32","0.64","1.28")
BATCH = 8192
GRID = dict(part=["tests",*(f"{mode}_{s}_{j}" for mode,s,j in product(CASES,SCALES,range(4)))])


def projection(y):
    x = .5*(y[...,2:]+y[...,:-2])
    z = y[...,1:-1]
    x = x-x.mean(axis=-1,keepdims=True)
    z = z-z.mean(axis=-1,keepdims=True)
    def side(sign):
        v = x+sign*z
        norm = (v*v).sum(axis=-1)
        t = np.clip((x*v).sum(axis=-1)/np.where(norm==0.,1.,norm),0.,.5)
        return np.linalg.norm(x-t[...,None]*v,axis=-1),sign*t/(1-t)
    a,u = side(1)
    b,v = side(-1)
    return np.minimum(a,b),np.where(a<=b,u,v)


def defect(y):
    d,c = projection(y)
    return dict(distance=float(d),cosine=float(c))


def distortion(kappa,mod):
    return .5*(mod/(1.-mod)+(sqrt(kappa)-1)/(sqrt(kappa)+1))


def kernel(u):
    return 1.+2*exp(-.5*u*u)/(-expm1(-1.5*u*u)) if u>0 else float("inf")


def bound(n,u):
    m = len(o.trace(n,"red")["p"])
    return exp(min(0.,log(P0[n])+(m-1)*log(kernel(u))))


def cap(n,alpha):
    assert P0[n]<alpha<1
    return brentq(lambda u:bound(n,u)-alpha,0.,20.)


def theory():
    y = np.array(o.trace("2","red")["p"])
    w = o.OLD["summary"]["2"]["grey"]["sample"]
    m = len(y)
    d = defect(y)
    eta = distortion(KAPPA,MOD)
    cases = {}
    for alpha in (.05/3,.005,.0005,.00005):
        shock = chi.isf(alpha/2,m-1)
        fixed = chi.isf(alpha/2,m)
        student = sqrt(m*f.isf(alpha/2,m,m-1))
        upper = {n:cap(n,alpha) for n in P0}
        def compare(error,noise):
            remaining = d["distance"]-sqrt(m)*(error+.00005)-noise
            lower = float(2*max(0.,remaining)/shock)
            return dict(minimum=lower,noise=float(noise),error=float(error),
                        critical_ratio={n:x/lower if lower else None for n,x in upper.items()},
                        bounds={n:bound(n,int(n)/2*lower) for n in P0},
                        ratio40=bound("90",40*lower))
        baseline = compare(eta,w*student)
        max_eta = {n:float((d["distance"]-w*student-.5*shock*upper[n]/(int(n)/2))/sqrt(m)-.00005)
                   for n in P0}
        cases[str(alpha)] = dict(alpha=alpha,upper=upper,student=baseline,max_eta=max_eta,
                fixed={str(noise):compare(eta,fixed*noise) for noise in (w,.03,.04,.06,.10)},
                sensitivity={str(e):compare(e,w*student) for e in (0.,.05,.10,.15)})
    return dict(p0=P0,kappa=KAPPA,modulation=MOD,distortion=eta,defect=d,grey=w,cases=cases)


def run(k):
    if k=="tests":
        group = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_motion")
        tests = unittest.TextTestRunner().run(group)
        return dict(ok=tests.wasSuccessful(),tests=tests.testsRun)
    mode,s,j = k.split("_")
    pulse,profile = CASES[mode]
    result = {}
    for n in ("2","30","60","90"):
        original = np.array(o.trace(n,"red")["p"])
        m = len(original)
        rng = np.random.default_rng([880912,int(n),int(j)])
        shape = (BATCH,m)
        shocks = np.cumsum(rng.normal(size=shape),axis=1)
        shocks -= shocks[:,0:1].copy()
        initial = rng.uniform(-pi,pi,(BATCH,1))
        noise = rng.normal(size=shape)*o.OLD["summary"][n]["grey"]["sample"]
        d,a,b,g,h = RANGE["results"][n+"/"+pulse]["-3.5/"+profile]["red"]["terms"]
        for law,ratio in (("scaled",int(n)/2),("equal",1.)):
            if law=="equal" and (n=="2" or float(s)==0.):
                continue
            for turn in (0,1,2):
                phi = initial+float(s)*ratio*shocks+(turn*pi/2)*np.arange(m)
                u,v = np.cos(phi),np.sin(phi)
                y = (d+a*u-b*v)/(1+g*u-h*v)+noise
                spans = np.ptp(y,axis=1)
                entry = dict(small=int(np.sum(spans<=np.ptp(original)+.0001)),
                             mean=float(spans.mean()))
                if n=="2":
                    entry["rough"] = int(np.sum(projection(y)[0]>=defect(original)["distance"]))
                result[f"{n}/{law}/{turn}"] = entry
    return result


def compare():
    data,digests = collect("world-trial-motion-run",GRID,lambda q:q["sources"]==SOURCES)
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] else ["tests"]
    result = {}
    for mode,s in product(CASES,SCALES):
        packets = [data[f"{mode}_{s}_{j}",]["row"] for j in range(4)]
        cases = {}
        for case in packets[0]:
            def group(key):
                vals = [p[case][key] for p in packets]
                if key=="mean":
                    return sum(vals)/4
                return dict(count=sum(vals),first=sum(vals[:2]),last=sum(vals[2:]),
                            rank=(1+sum(vals))/(1+4*BATCH))
            cases[case] = {name:group(name) for name in packets[0][case]}
        result[mode+"/"+s] = cases
    return dict(inputs=digests,sources=SOURCES,flags=flags,tests=tests,samples=4*BATCH,
                analytic=theory(),simulations=result)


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
