"""Conditional finite-probe test at the measured Stanford heights."""
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from foundations.five_dimensional_model.clock_and_fall.ring import phase

HERE = Path(__file__).parent
FILES = ("velocity.md","velocity.py","test_velocity.py","phase_results.json")
SOURCES = {k:sha(HERE/k) for k in FILES}|{k:sha(phase.HERE/k) for k in ("phase.py","fig2.csv")}
HEIGHTS = sorted({q.height for q in phase.readings()})
CHANNELS = ("wide","upper","lower")
LAWS = ("pair","skew","gauss5","gauss9","gauss17","bias")
GRID = dict(part=["tests",*(f"{i}-{c}-{t}-{n}" for i,c,t,n in
            product(range(6),CHANNELS,(0,380,1000),(64,256)))])


def disk(channel,tau,width=.002):
    def f(v):
        return F(str(v))
    a,b,T = map(f,(phase.INNER,phase.OUTER,phase.T))
    n = 52 if channel=="wide" else 4
    strength = f(phase.RECOIL_MASS)*f(phase.G)*f(phase.MASS)/f(phase.HBAR)
    area = n*f(phase.HBAR)*f(phase.K)*T*T/(2*f(phase.RECOIL_MASS))
    mean = T+f(tau)
    B1 = strength*area*2*mean/(a*b*(a+b))
    B2 = strength*area*2*(mean**2+T*T/6)/(a*a*b*b)
    d = f(width)**2*(B2+B1**2)/2
    if d>=1:
        raise ValueError("unbounded angle")
    return 2*(52//n)*d/(1-d*d)


def dist(name):
    if name.startswith("gauss"):
        x,w = np.polynomial.hermite.hermgauss(int(name[5:]))
        return x*np.sqrt(2),w/np.sqrt(np.pi)
    if name=="skew":
        return np.array([-.5,2.]),np.array([.8,.2])
    if name=="pair":
        return np.array([-1.,1.]),np.array([.5,.5])
    if name=="bias":
        return np.ones(1),np.ones(1)
    raise ValueError(name)


def fringe(h,channel,tau,panels):
    w,s,z,d = np.asarray(list(phase.time_samples(h,panels))).T
    t = np.array([q for lo,hi in ((-phase.T,0.),(0.,phase.T)) for q,v in
                  phase.gauss4(lo,hi,panels)])+phase.T+tau
    mid = z+dict(wide=0,upper=1,lower=-1)[channel]*s
    scale = 1 if channel=="wide" else 13
    dz = s/scale
    strength = -phase.RECOIL_MASS*phase.G*phase.MASS/phase.HBAR
    def potential(x):
        return sum(weight*2/(np.hypot(phase.INNER,x-y)+np.hypot(phase.OUTER,x-y))
                   for y,weight in phase.gauss4(-phase.HEIGHT/2,phase.HEIGHT/2,2))/phase.HEIGHT
    def angle(x):
        shift = mid+.002*x[:,None]*t
        return np.asarray([strength*((potential(shift+dz-l)-potential(shift-dz-l))@w)
                           for l in (0.,d)])
    central = angle(np.zeros(1))[:,0]
    trials = {}
    bound = disk(channel,tau)
    for k in LAWS:
        x,p = dist(k)
        delta = angle(x)-central[:,None]
        visibility = np.exp(1j*delta)@p
        p1,p2 = np.angle(visibility)
        trials[k] = dict(change=float(scale*(p1-p2)),visibility=abs(visibility).tolist(),
                         mean_change=float(scale*((delta[0]-delta[1])@p)))
    return dict(central=float(scale*(central[0]-central[1])),trials=trials,bound=float(bound),
                exact=[str(bound.numerator),str(bound.denominator)])


def run(part):
    if part=="tests":
        s = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_velocity")
        z = unittest.TextTestRunner().run(s)
        return dict(ok=z.wasSuccessful(),tests=z.testsRun)
    i,c,t,n = part.split("-")
    return fringe(HEIGHTS[int(i)],c,int(t)/1000,int(n))


def score():
    data,ids = collect("world-probe-run",GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    tests = rows.pop("tests")
    flags = [] if tests["ok"] else ["tests"]
    archive = json.loads((HERE/"phase_results.json").read_bytes())["standard"]["nominal"]
    old = {(z["height"],z["channel"]):z for z in archive}
    max_shift = max_resolution = max_central = 0.
    summary = {}
    for key,q in rows.items():
        i,c,t,n = key.split("-")
        h = HEIGHTS[int(i)]
        for k,r in q["trials"].items():
            if k!="bias":
                max_shift = max(max_shift,abs(r["change"]))
                if abs(r["change"])>=q["bound"]:
                    flags.append(key)
        if n=="64":
            continue
        a = old[h,c]
        coarse = rows[f"{i}-{c}-{t}-64"]
        max_resolution = max(max_resolution,max(abs(r["change"]-coarse["trials"][k]["change"])
                                             for k,r in q["trials"].items()))
        max_central = max(max_central,abs(q["central"]-a["local"]))
        deficit = abs(a["local"]-a["observed"])-2*np.hypot(a["se"],a["local_position_se"])
        if deficit>0:
            integration = phase.phase_quadrature_bounds(512)[CHANNELS.index(c)]
            summary[key] = dict(height=h,nominal=a["local"],required=float(deficit),
                        analytic_bound=q["bound"],initial_integration_error=integration,
                        minimum_remaining=float(deficit-integration-q["bound"]),
                        gaussian=q["trials"]["gauss17"]["change"],bias=q["trials"]["bias"]["change"],
                        largest_sampled=max(abs(v["change"]) for k,v in q["trials"].items() if k!="bias"))
    return dict(inputs=ids,sources=SOURCES,grid=rows,tests=tests,flags=flags,summary=summary,
                max_shift=max_shift,max_resolution=max_resolution,max_central=max_central)


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        z = run(part)
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=z))
        verdict("gap" if part=="tests" and not z["ok"] else "diagnostic")
    else:
        z = score()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
