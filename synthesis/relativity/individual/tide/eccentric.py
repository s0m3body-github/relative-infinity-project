"""Non-uniform orbital motion with the same two contacts and projection rules."""
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from gravity.compact_binary.strong_fall.moving_shell.stress.delay import records as b
from gravity.compact_binary.strong_fall.records import PI
from gravity.spherical_collapse.exterior.interval import I
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect

HERE = Path(__file__).parent
OBS = b.HERE/"results"/"study.json"
ARCHIVE = json.loads(OBS.read_bytes())["experiments"]
FILES = [HERE/f for f in ("eccentric.py","test_eccentric.py","eccentric.md","source.py")]
SOURCES = {p.name:sha(p) for p in [*FILES,OBS,Path(b.__file__),b.HERE/"results"/"archive.json"]}
NAMES = ("b1913","j1757")
KINDS = ("crossing","calibrated")
LEVELS = (4096,32768,262144)
POINTS = ("mid","lo","hi")
GRID = dict(part=["tests",*("-".join((name,kind,str(n),i,j))
             for name,kind,n,i,j in product(NAMES,KINDS,LEVELS,POINTS,POINTS))])


def entry(name,kind):
    row, = [v for v in ARCHIVE if v["case"]==f"{name}-{kind}-delay"]
    return row


def settings(name,row):
    (p,dp),(ecc,de),_,_ = b.orbit(name)
    t,dt = row["seconds"],row["delay_half_range"]
    def section(x,w):
        return I(F(x)-F(w),F(x)+F(w))
    return ecc,section(ecc,2*de),t/(86400*p),section(t,dt)/(section(p,2*dp)*86400)


def integrate(e,cycles,crossing,n):
    M = (np.arange(n)+.5)*(2*np.pi/n)
    def orbit(time):
        E = time.copy()
        for _ in range(10):
            E -= (E-e*np.sin(E)-time)/(1-e*np.cos(E))
        if np.max(abs(E-e*np.sin(E)-time))>2.e-13:
            raise ArithmeticError("Kepler equation")
        norm = 1-e*np.cos(E)
        return (np.cos(E)-e)/norm, np.sqrt(1-e*e)*np.sin(E)/norm
    def wave(time):
        c,s = orbit(time)
        u = 1+e*c
        a = -e*s*u**2
        j = a-4j*u**3
        fixed = j*(c+1j*s)**2
        cc,ss = orbit(time-np.pi*crossing)
        return a/np.sqrt(3),j,fixed,fixed*(cc-1j*ss)**2
    new = wave(M)
    old = wave(M-2*np.pi*(cycles%1))
    w = 16*(1-e*e)**1.5*(1+73*e*e/24+37*e**4/96)
    def power(x,y):
        return float(np.mean(x*x+abs(y)**2)/w)
    if abs(power(*new[:2])-1)>1.e-11:
        raise ArithmeticError("Kepler normalization")
    out = {}
    for i,law in enumerate(("tidal","fixed","late"),1):
        p = power((new[0]+old[0])/2,(new[i]+old[i])/2)
        q = power(new[0]-old[0],new[i]-old[i])
        if abs(p+q/4-1)>1.e-10:
            raise ArithmeticError("power balance")
        out[law] = p
    cells = round(cycles*n)
    out.update(links=cells,rounded=power((new[0]+np.roll(new[0],cells))/2,
                                       (new[1]+np.roll(new[1],cells))/2))
    return out


def envelope(inputs,beta):
    _,e,_,turns = inputs
    k2 = 1-e*e
    k3 = k2*k2.sqrt()
    u = 1+e
    W = 16*k3*(1+73*e*e/24+37*e*e*e*e/96)
    A = e*u*u+2*e*e*u
    B = 12*e*u*u
    grad = (4*A*A/3+B*B/2)*u*u/k3
    delta = 2*PI*turns
    maxloss = delta*delta*grad/W
    # Positive projection on the first cosine harmonic of the tangential part.
    vals = []
    for c in (I(3).sqrt()/2,I(F(1,2)),I(0),I(F(-1,2))):
        x = k2/(1-e*c)
        vals.append(4*x*x*x)
    lower = sum(2*min((1-e.high)*F(j,6), F(5-j,6))*
                max(F(0),vals[j-1].low-vals[j].high) for j in (1,2,3))/PI.high
    start = turns.low//1
    dist = max(F(0),min(turns.low-start, start+1-turns.high))
    minloss = 8*lower*lower*(2*dist)**2/W.high
    scale = beta*(1-beta)
    return I(max((1-2*beta)**2,1-scale*maxloss.high),1-scale*minloss)


def run(part):
    if part=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_eccentric")
        result = unittest.TextTestRunner().run(suite)
        if not result.wasSuccessful():
            raise ArithmeticError("control failure")
        return result.testsRun
    name,kind,n,a,b0 = part.split("-")
    old = entry(name,kind)
    e,er,cycles,cr = settings(name,old)
    def choose(x,iv,key):
        return {"mid":x,"lo":float(iv.low),"hi":float(iv.high)}[key]
    return integrate(choose(e,er,a),choose(cycles,cr,b0),settings(name,entry(name,"crossing"))[2],int(n))


def compare(old,power,limit):
    point = old["comparison"]["points"][0]
    base = old["conservative_inputs"]
    error = old.get("external_fs",{}).get("range",[0,0])
    lo,hi = map(F,base["band"])
    x,y = map(F,error)
    low,high = [F(old["metrics"]["observed_"+tag]) for tag in ("low","high")]
    outer = I(lo*limit.high+x,hi*limit.low+y)
    guaranteed = lo*limit.low+x<=high and hi*limit.high+y>=low
    passed = "pass" if guaranteed else "miss" if outer.high<low or outer.low>high else "unresolved"
    change = base["central"]*(power-1)
    forecast = point["standard"]+change
    extra = {}
    if "vlbi_distance_control" in old:
        c = old["vlbi_distance_control"]
        extra.update(vlbi=c,residual_vlbi=forecast-c["observed_fs"])
    if "external_fs" in old:
        extra.update(external=old["external_fs"],distance_control={k:v["reference"]+change
                     for k,v in old["distance_residuals_fs"].items()})
    return dict(power=power,limits=[float(limit.low),float(limit.high)],
                prediction=forecast,residual=forecast-point["observed"],outcome=passed,
                outer=[float(outer.low),float(outer.high)],**extra)


def score():
    data,ids = collect("individual-tide-eccentric-run",GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    result = {}
    for name,kind in product(NAMES,KINDS):
        old = entry(name,kind)
        inputs = settings(name,old)
        trials = {key:z for key,z in rows.items() if key.startswith(f"{name}-{kind}-")}
        latest = trials[f"{name}-{kind}-{LEVELS[-1]}-mid-mid"]
        if abs(latest["fixed"]-old["power"])>1.e-9:
            raise ArithmeticError("lost Bessel calibration")
        change = max(abs(trials[f"{name}-{kind}-{LEVELS[-1]}-{a}-{c}"][k]-
                         trials[f"{name}-{kind}-{LEVELS[-2]}-{a}-{c}"][k])
                     for a,c,k in product(POINTS,POINTS,("fixed","tidal","late")))
        record = dict(reference=old["comparison"],previous=old["status"],criterion=old["criterion"],
                      input_s=old["seconds"],central=latest,refinement=change)
        for tag,beta in (("equal",F(1,2)),("quarter",F(1,4))):
            bound = envelope(inputs,beta)
            def power(v):
                return 1-4*float(beta*(1-beta))*(1-v["tidal"])
            if not all(float(bound.low)-1.e-12<=power(v)<=float(bound.high)+1.e-12
                       for v in trials.values()):
                raise ArithmeticError("trial outside analytic bounds")
            record[tag] = compare(old,power(latest),bound)
        result[old["case"]] = record
    return dict(sources=SOURCES,inputs=ids,results=result,grid=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=run(part)))
    else:
        evidence("summary",score())
    verdict("diagnostic")
