"""Independent vectorized transport, periodicity and continuous power enclosures."""
from fractions import Fraction as F
from itertools import product
import json
from math import factorial
from pathlib import Path
import sys
import unittest

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from simulator import world
from synthesis.consolidation.shear.summarize import collect
from synthesis.relativity.individual.tide import eccentric as old
from synthesis.relativity.individual.tide.eccentric import I, PI

HERE = Path(__file__).parent
FILES = [HERE/f for f in ("protocol.md","test_crossing.py","crossing.py")]
SOURCES = {p.name:sha(p) for p in [*FILES,Path(world.__file__),old.OBS,Path(old.__file__),
                                   Path(old.b.__file__),old.HERE/"eccentric.json"]}


def binary(name):
    (p,e,advance,gamma) = [v for v,_ in old.b.orbit(name)]
    a,b = old.b.pk_masses(p,e,advance,gamma)
    t = old.b.eclipses.T_SUN
    return world.Orbit(t*a,t*b,86400*p,e)


def wave(e,turns,n):
    M = (np.arange(n)+.5)*(2*np.pi/n)
    def signal(t):
        E = t.copy()
        for _ in range(10):
            E -= (E-e*np.sin(E)-t)/(1-e*np.cos(E))
        if np.max(abs(E-e*np.sin(E)-t))>2.e-13:
            raise ArithmeticError("Kepler equation")
        bearing = (np.cos(E)-e+1j*np.sqrt(1-e*e)*np.sin(E))/(1-e*np.cos(E))
        u = 1+e*bearing.real
        a = -e*bearing.imag*u**2
        radial = a-4j*u**3
        return a/np.sqrt(3),radial,bearing**2
    z,r,b = signal(M)
    w,q,d = signal(M-2*np.pi*(turns%1))
    x,y = r*b,q*d
    W = 16*(1-e*e)**1.5*(1+73*e*e/24+37*e**4/96)
    phase = np.exp(4j*np.pi*(turns%1))
    out = {}
    for key,v in (("fixed",y),("instant",q*b),("reverse",y/phase),("forward",y*phase)):
        s = (x+v)/2
        out[key] = float(np.mean(abs(s)**2+((z+w)/2)**2)/W)
        loss = np.mean(abs(x-v)**2+(z-w)**2)/(4*W)
        if abs(1-out[key]-loss)>1.e-11:
            raise ArithmeticError("two-channel balance")
        if key=="forward":
            out["dc"] = float(max(abs(np.mean(s)),abs(np.mean((z+w)/2))))
        if key=="instant":
            out["instant_dc"] = float(np.mean(s).real)
    return out


def harmonic3(e,k):
    # Coefficient of z^3 in (cos E - e + i k sin E)^2 (1-e cos E)
    # times exp[3e(z-1/z)/2]. Bessel tail after ten terms.
    if not 0<=e.low<=e.high<F(2,3):
        raise ValueError("outside the alternating-series proof")
    def bessel(m):
        t = 3*e/2
        v = I(1)
        for _ in range(m):
            v *= t
        v /= factorial(m)
        total = I(0)
        for j in range(10):
            total += v
            v = -v*t*t/((j+1)*(m+j+1))
        return total+I(0,v.high)
    r = ((1-k)/2,-e,(1+k)/2)
    a = (-e/2,I(1),-e/2)
    J = list(map(bessel,range(7)))
    c = sum(r[i]*r[j]*a[l]*J[6-i-j-l] for i,j,l in product(range(3),repeat=3))
    return c*27*k*k*k*k*k/2


def bounds(settings):
    _,e,_,turns = settings
    u = 1+e
    k = (1-e*e).sqrt()
    k3 = k*k*k
    W = 16*k3*(1+73*e*e/24+37*e*e*e*e/96)
    A = e*u*u+2*e*e*u
    B = 12*e*u*u
    grad = ((4*A*A/3+B*B/2)*u*u/k3).sqrt()
    delta = 2*PI*turns
    # Uniform demodulation, RMS derivative. |theta'-1| bounded at the two apses.
    freq = max((u*u/k3-1).high,(1-(1-e)*(1-e)/k3).high)
    amp = delta*(grad/W.sqrt()+2*freq)
    worst = (amp*amp/4).high
    a = harmonic3(e,k)
    if a.low<=0:
        raise ArithmeticError("unresolved harmonic")
    f = turns.low//1
    dist = max(F(0),min(turns.low-f,f+1-turns.high))
    least = (2*dist*a.low)**2/W.high
    # Re(C'(0)) = 7 e² in the instantaneous frame. Half share.
    rms = ((1+e*e/2)/k3).sqrt()
    dc = (delta*(7*e*e-delta*rms*grad)/2).low
    return I(max(F(0),1-worst),1-least),float(dc)


def run(part):
    if part=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_crossing")
        check = unittest.TextTestRunner().run(suite)
        if not check.wasSuccessful():
            raise ArithmeticError("conservation test failure")
        return check.testsRun
    name,kind,n,a,b = part.split("-")
    e,er,t,tr = old.settings(name,old.entry(name,kind))
    def pick(x,iv,key):
        return {"mid":x,"lo":float(iv.low),"hi":float(iv.high)}[key]
    return wave(pick(e,er,a),pick(t,tr,b),int(n))


def score():
    data,ids = collect("world-crossing-run",old.GRID,lambda r:r["sources"]==SOURCES)
    previous = json.loads((old.HERE/"eccentric.json").read_bytes())
    rows = {k:v["row"] for (k,),v in data.items()}
    result = {}
    for name,kind in product(old.NAMES,old.KINDS):
        rec = old.entry(name,kind)
        group = {k:v for k,v in rows.items() if k.startswith(f"{name}-{kind}-")}
        latest = group[f"{name}-{kind}-{old.LEVELS[-1]}-mid-mid"]
        historic = previous["results"][rec["case"]]["central"]
        iv,dc = bounds(old.settings(name,rec))
        if (abs(latest["fixed"]-rec["power"])>1.e-9 or
            abs(latest["instant"]-historic["tidal"])>1.e-11 or
            any(not float(iv.low)-1.e-12<=z["forward"]<=float(iv.high)+1.e-12
                or z["dc"]>1.e-11 or z["instant_dc"]<dc-1.e-12 for z in group.values())):
            raise ArithmeticError("lost control or enclosure")
        change = max(abs(group[f"{name}-{kind}-{old.LEVELS[-1]}-{a}-{c}"][k]-
                         group[f"{name}-{kind}-{old.LEVELS[-2]}-{a}-{c}"][k])
                     for a,c,k in product(old.POINTS,old.POINTS,latest))
        central = old.compare(rec,latest["forward"],iv)
        quarter = old.compare(rec,1-.75*(1-latest["forward"]),(1+3*iv)/4)
        if change>1.e-10:
            raise ArithmeticError("refine")
        if kind=="crossing":
            orbit = binary(name)
            external = rec.get("external_fs",{}).get("markers",{}).get("NE2025",{}).get("external_fs",0)
            prediction = 1.e15*orbit.rate()+external
            if (dc<=0 or abs(prediction-central["prediction"])>1.e-5 or
                central["outcome"]!="pass" or quarter["outcome"]!="pass"):
                raise ArithmeticError("direct prediction or crossing decision")
            central.update(direct=prediction,direct_signed=prediction-rec["comparison"]["points"][0]["observed"])
        result[rec["case"]] = dict(reference=rec["comparison"],previous=rec["status"],
            inputs=rec["conservative_inputs"],criterion=rec["criterion"],duration=rec["seconds"],
            forward=central,quarter=quarter,central=latest,refinement=change,
            dc_lower=dc if dc>0 else None,max_dc=max(z["dc"] for z in group.values()))
    return dict(sources=SOURCES,inputs=ids,results=result,grid=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=run(part)))
    else:
        evidence("summary",score())
    verdict("diagnostic")
