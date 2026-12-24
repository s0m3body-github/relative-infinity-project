"""Bound the contrast lost to smooth differential illumination of two finite arms."""
from itertools import product
from math import exp, pi, sqrt
from pathlib import Path
import json
import sys
import unittest

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from .. import paths
from ... import pulse

HERE = Path(__file__).parent
FILES = ("smooth.py","smooth.md","test_smooth.py","ladder_results.json","accuracy_results.json")
SOURCES = {k:sha(HERE/k) for k in FILES}|{k:sha(HERE.parent/k) for k in
            ("paths.py","profiles_results.json","figure37.csv")}|{"phase.py":sha(pulse.phase.HERE/"phase.py")}
DATA = json.loads((HERE.parent/"profiles_results.json").read_bytes())["spectrum"]["data"]
PEAK = json.loads((HERE/"ladder_results.json").read_bytes())["observations"]["30"]["contrast"]
CMIN = 2*PEAK["low"]-PEAK["value"]-.001
NMIN = DATA[1][1]-2*DATA[1][2]
GAMMA = 33.4/(2*26.6)
W = .020
ZR = W**2*pulse.phase.K/4
SPACING = (300,1000,3000)
TILT = (0,.5,2,5)
OFFSET = (0,5)
SIZE = (.5,1)
ORDERS = (8,16)
TRIALS = list(product(SPACING,TILT,OFFSET,SIZE))
GRID = dict(part=["tests",*("_".join(map(str,p)) for p in product(SPACING,TILT,OFFSET,SIZE,ORDERS))])


def required(norm):
    low = [{"x":x,"value":CMIN*max(0.,1-(f+2*e)/norm)/abs(x)} for x,f,e in DATA if x]
    return dict(rows=low,positive=max((z for z in low if z["x"]>0),key=lambda z:z["value"]),
                changed=low[0],normalization=norm)


def arms(d):
    # The upper branch starts at one, the lower at zero. Exchange at T.
    t0 = 0.
    z = np.zeros(2)
    momentum = np.zeros(2)
    result = []
    for t,j,area,arm in paths.schedule(30,d*1.e-6):
        z += 2*pulse.phase.RECOIL*momentum*(t-t0)
        t0 = t
        result.append([*z,area*pi])
        if t==0:
            momentum[0] = 1.
        elif t==paths.T:
            assert tuple(momentum)==(1.,0.)
            momentum = momentum[::-1].copy()
        elif area==1.:
            i = 1-arm
            assert momentum[i] in (j,j+1)
            momentum[i] = 2*j+1-momentum[i]
    out = np.asarray(result)
    assert abs(out[-1,0]-out[-1,1])<1.e-12
    t = np.array([s[0] for s in paths.schedule(30,d*1.e-6)])-paths.T
    out[:,:2] -= out[29,:2].mean()+(.5*pulse.phase.GRAVITY*t**2+15*pulse.phase.RECOIL*t)[:,None]
    return out


def constants(t):
    return 1/ZR+2*exp(-.5)*abs(t)/W,8/(W*ZR)+4*abs(t)/W**2


def intensity(x,y,z,t):
    q = 1+(z/ZR)**2
    return np.exp(-2*((x-t*z)**2+y*y)/(W*W*q))/q


def cap(d,t,size):
    g,h = constants(t*.001)
    a,b,w = arms(d).T
    sep = abs(a-b)
    global_max = g*sep
    local = size*.001*(sqrt(2)*h*sep+2*g)
    best = float(GAMMA*(w@np.minimum(global_max,local)))
    checks = {}
    for gain in (.5,1,2):
        def incompatible(norm):
            return [x for x,f,e in DATA if x and norm*(1-abs(x)*best*gain/CMIN)>f+2*e]
        checks[str(gain)] = dict(fixed=incompatible(1.),floating=incompatible(NMIN))
    return dict(G=g,H=h,area_distance=float(w@sep),max_distance=float(max(sep)),
                unlimited_size=float(GAMMA*(w@global_max)),limit=best,
                gain_min=required(NMIN)["positive"]["value"]/best,checks=checks)


def example(d,t,offset,size,n):
    nodes,weights = np.polynomial.hermite.hermgauss(n)
    x,y,z = [q.ravel() for q in np.meshgrid(*(3*[nodes*sqrt(2)*size*.001]),indexing="ij")]
    x += offset*.001
    weight = np.einsum("i,j,k->ijk",weights,weights,weights).ravel()/pi**1.5
    assert abs(weight.sum()-1)<1.e-12
    yphase = np.zeros_like(x)
    for a,b,w in arms(d):
        yphase += w*GAMMA*(intensity(x,y,z+a,t*.001)-intensity(x,y,z+b,t*.001))
    mean = float(weight@yphase)
    sd = sqrt(float(weight@((yphase-mean)**2)))
    values = [weight@np.exp(1j*u*yphase) for u,_,_ in DATA]
    pred = [float(abs(z)) for z in values]
    return dict(mean=mean,sd=sd,pred=pred,pulls=[(p-f)/e for p,(_,f,e) in zip(pred,DATA)],
                phase=[float(np.angle(z)) for z in values])


def run(k):
    if k=="tests":
        s = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_smooth")
        x = unittest.TextTestRunner().run(s)
        return dict(ok=x.wasSuccessful(),tests=x.testsRun)
    d,t,a,b,n = map(float,k.split("_"))
    return example(d,t,a,b,int(n))


def score():
    data,digests = collect("world-smooth-light-run",GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:x["row"] for (k,),x in data.items()}
    tests = rows.pop("tests")
    flags = [] if tests["ok"] else ["tests"]
    bounds = {f"{d}_{t}":cap(d,t,1) for d,t in product(SPACING,TILT)}
    worst = {"sd":0.,"pred":0.,"phase":0.}
    results = {}
    for d,t,a,b in TRIALS:
        key = f"{d}_{t}_{a}_{b}"
        lo,hi = [rows[f"{key}_{n}"] for n in ORDERS]
        change = {k:float(np.max(abs(np.asarray(lo[k])-hi[k]))) for k in worst}
        worst = {k:max(worst[k],change[k]) for k in worst}
        if max(change.values())>.001 or hi["sd"]>cap(d,t,b)["limit"]+1.e-12:
            flags.append(key)
        results[key] = hi|{"refinement":change}
    return dict(inputs=digests,sources=SOURCES,tests=tests,flags=flags,observations=DATA,
                minimum_peak=CMIN,minimum_norm=NMIN,rayleigh_m=ZR,gamma=GAMMA,fixed=required(1.),
                floating=required(NMIN),bounds=bounds,examples=results,refinement=worst,
                ranges=[dict(x=x,minimum=min(p["pred"][i] for p in results.values()),
                             maximum=max(p["pred"][i] for p in results.values()),
                             least_pull=min(p["pulls"][i] for p in results.values()))
                        for i,(x,f,e) in enumerate(DATA)])


if __name__=="__main__":
    if len(sys.argv)>1:
        k = sys.argv[1]
        z = run(k)
        evidence("reading",dict(parameters=dict(part=k),sources=SOURCES,row=z))
        verdict("diagnostic" if z.get("ok",True) else "gap")
    else:
        z = score()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
