"""Drop the number, locations and strengths of contacts from the timing decision."""
from fractions import Fraction as F
import json
from math import cos, radians, tau
from pathlib import Path
import sys
import unittest

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import crossing as c, readings as r

old,I,b = c.old,c.I,r.binaries
CASES = (*old.NAMES,"j0737","j2222")
GRID = dict(part=["tests",*CASES])
SOURCES = {**r.SOURCES,**{f:sha(r.HERE/f) for f in ("support.py","test_support.py","edition.json")}}


def central(name):
    if name in old.NAMES:
        return c.binary(name)
    if name=="j0737":
        x,y,d,e,t = map(float,b.AXES)
        period = d*b.DAY
        mass = (tau/period)**2*((x+y)/cos(radians(t)))**3
        return r.world.Orbit(mass*y/(x+y),mass*x/(x+y),period,e)
    if name=="j2222":
        data = json.loads((r.study.HERE/"j2222.json").read_bytes())
        m,n = [data[k][0]*b.eclipses.T_SUN for k in ("wd_mass_solar","pulsar_mass_solar")]
        return r.world.Orbit(m,n,data["days"][0]*b.DAY,float(data["eccentricity"][0]))
    raise ValueError(name)


def guarantee(name):
    # For any probability measure on [0,D], Var(t) <= D²/4, attained by two equal ends.
    if name in old.NAMES:
        rec = old.entry(name,"crossing")
        inp = old.settings(name,rec)
        floor = c.bounds(inp)[0].low
        z = old.compare(rec,1,I(floor,1))
        return dict(floor=float(floor),inside=z["outcome"]=="pass",envelope=z["outer"],
                    max_turns=float(inp[-1].high))
    D = F(1,1000)
    if name=="j0737":
        small,large = b.double_endpoints()
        x,y,p,_,t = large
        if not (t<3 and 2*(x+y)<D*p*b.DAY*F(99,100)):
            raise ArithmeticError("crossing too long")
        ecc = I(small[3],large[3])
        # Every response has a point on both sides. A continuous homotopy
        # along the mass and tilt interval gives the required intersection.
        a = b.projected_decay(*large)
        h = b.projected_decay(*small)
        floor = c.bounds((None,ecc,None,I(0,D)))[0].low
        left,right = -(a.low*floor),-h.high
        ok = left<F("-1.24794") and right>F("-1.247624")
    elif name=="j2222":
        data = json.loads((r.study.HERE/"j2222.json").read_text())
        m,n,d,e = [F(str(data[k][0])) for k in ("wd_mass_solar","pulsar_mass_solar","days","eccentricity")]
        if not 2*F("4.925490947e-6")*(m+n)<9*d*86400*D**3:
            raise ArithmeticError("central crossing too long")
        floor = c.bounds((None,I(e),None,I(0,D)))[0].low
        a,h = b.period_change(d,e,m,n,F("1e-27"))
        left,right = a*10**15,h*floor*10**15
        ok = F("-29.49")<left<=right<F(".89")
    else:
        raise ValueError(name)
    return dict(floor=float(floor),inside=ok,envelope=[float(left),float(right)],max_turns=float(D))


def sweep(orbit,n):
    # Integrate the input once. Each Fourier component then sees its own
    # complex phase at every contact. A shared shift cannot change the work.
    z = np.asarray([orbit.current((j+.5)/n) for j in range(n)])
    w = abs(np.fft.fft(z,axis=0)/n)**2
    W = w.sum()
    freq = np.fft.fftfreq(n,1/n)
    ang = -2j*np.pi*orbit.crossing/orbit.period
    def trial(taps,weights):
        amp = sum(p*np.exp(ang*t*(freq[:,None]-np.array([2,0]))) for t,p in zip(taps,weights,strict=True))
        return float((w*abs(amp)**2).sum()/W)
    two = trial([0,1],[.5,.5])
    rng = np.random.default_rng(20261222)
    trials = [trial(rng.uniform(size=k),rng.dirichlet(np.ones(k))) for k in (3,7,31,97) for _ in range(3)]
    return dict(two=two,single=trial([.73],[1]),minimum=min(trials),maximum=max(trials),trials=trials)


def run(part):
    if part=="tests":
        tests = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromName(__package__+".test_support"))
        if not tests.wasSuccessful():
            raise ArithmeticError("failed support proof")
        return tests.testsRun
    result = guarantee(part)
    orbit = central(part)
    x = sweep(orbit,32768)
    if (not result["inside"] or x["minimum"]<result["floor"] or x["maximum"]>1+1.e-12 or
        abs(x["single"]-1)>1.e-12 or abs(x["two"]-orbit.power_ratio())>1.e-11):
        raise ArithmeticError("enclosure or Fourier control")
    return dict(**result,**x,period=orbit.period,eccentricity=orbit.e,
                masses_s=[orbit.m1,orbit.m2],crossing=orbit.crossing,rate=orbit.rate())


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=run(part)))
    else:
        data,ids = r.collect("world-support-run",GRID,lambda z:z["sources"]==SOURCES)
        evidence("summary",dict(sources=SOURCES,inputs=ids,results={k:v["row"] for (k,),v in data.items()}))
    verdict("diagnostic")
