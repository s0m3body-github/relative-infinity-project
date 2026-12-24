"""Separate changing axes from physically carrying a stored orbital tensor."""
import cmath
from fractions import Fraction as F
import io
import json
from pathlib import Path
import sys
import unittest

import numpy as np

from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from .. import hermes as h
from ..limit import I,U,c,K1,K2,feedback

HERE=Path(__file__).parent
FILES=("hermes-velocity.json","hermes-examples.json","fits.json")
SOURCE=dict(previous=h.SOURCE,files={k:sha(HERE/k) for k in
            ("transport.py","test_transport.py","transport.md")},
            data={k:sha(HERE.parent/k) for k in FILES})
K=(F(K1),F(K2))
TEMPS=dict(older=(16530,8700),updated=(16700,10370))
RUNS={"same":(5,5),"both1":(1,1),"both5":(5,5),"both10":(10,10),
      "both20":(20,20),"first":(5,100),"second":(100,5)}
MAXIMA=(1,2.5,5,10,20)
SPECTRA=h.r.c.orbits.ECLIPSE


def geometries():
    speeds,boxes,optics=[json.loads((HERE.parent/k).read_bytes()) for k in FILES]
    states=[]
    def add(name,d):
        states.append(dict(name=name,state=d["state"],K1=d["k1"],K2=d["k2"],
                           spin=d["spin"],reference=d["rate"]))
    for setting,value in sorted(speeds["results"].items()):
        for kind in ("spin","zero"):
            add("velocity/"+setting+"/"+kind,value["examples"][kind]["prompt"])
    for name,value in sorted(boxes["results"].items()):
        add("box/"+name,value["witnesses"]["eclipses/prompt"]["prompt"])
    for name,value in sorted(optics["groups"].items()):
        z=value["fits"]["all"]["optical"]
        if not (z["optical"] and z["converged"] and z["gates"]["all"]):
            raise ArithmeticError("invalid optical point")
        add("gemini/"+name,dict(**z,spin=1,rate=z["rates"]["full/prompt"][0]))
    return states


STATES=geometries()
GRID=dict(index=list(range(len(STATES))),case=list(RUNS))


def frames(omega,spin,delay,axes,mobile):
    drive=cmath.exp(-2j*(omega-axes)*delay)
    rotate=cmath.exp(2j*((spin if mobile else 0)-axes)*delay)
    return drive*rotate


def tensor(omega,spin,delay):
    # Independent Cartesian representation for the two real components.
    def rot(x):
        a,b=np.cos(x),np.sin(x)
        return np.array([[a,-b],[b,a]])
    n=rot(-omega*delay)[:,0]
    q=2*np.outer(n,n)-np.eye(2)
    R=rot(spin*delay)
    out=R@q@R.T
    return complex(out[0,0],out[0,1])


def direct(state,lag):
    x,y,a,b,_=state
    axis=h.a.SCALE*(x+y)**(1/3)
    u=2*np.sqrt((x+y)*np.array([(a/axis)**3/x,(b/axis)**3/y]))
    terms=[]
    for j,(periods,weights) in enumerate(h.a.MODES):
        phase=u[j]*periods
        terms.append(weights@(np.exp(-1j*phase)*np.exp(1j*phase*(1-float(lag[j])))))
    return float(abs((3+(y*terms[0]+x*terms[1])/(x+y))/4)**2)


def cap(mass,temp,rate,k):
    return c.e.cap(mass,temp,rate)/(5*k)


def heat(masses,rate,loads):
    return {name:[float((cap(m,t,rate,k)-v).low)
                  for m,t,k,v in zip(masses,temps,K,loads,strict=True)]
            for name,temps in TEMPS.items()}


def bands(mag):
    checks={key+str(n):(mag.low>=h.band(key,n)[0] and mag.high<=h.band(key,n)[1])
            for key in h.PRINTS for n in (1,2)}
    checks["survey"]=mag.low>=F(h.a.p.L) and mag.high<=F(h.a.p.H)
    return checks


def rate(mag):
    v=-float(mag.low)
    clocks=h.r.clocks(v)
    return dict(signed=v,interval96=[mag.a,mag.b],passes=bands(mag),
                residual={name:v+float(q[0]) for name,q in h.PRINTS.items()},
                eight=clocks["eight"]["joint_square"],eleven=clocks["eleven"]["joint_square"])


def power(masses,frequencies,lag):
    x,y=masses
    (a,b),(d,e)=[c.e.phasors(freq*l,key) for key,freq,l in
                 zip(SPECTRA,frequencies,lag,strict=True)]
    re=(3+(y*a+x*d)/(x+y))/4
    im=(y*b+x*e)/(4*(x+y))
    return re*re+im*im


def continuous(G,masses,frequencies,fs):
    # Exact moments of the binary64 weights and periods. Control all phases
    # inside the two-dimensional lag rectangle, even though its edges differ.
    x,y=masses
    moments=[]
    for name in SPECTRA:
        _,times,weights,_=h.r.c.orbits.load(name)
        if min(weights)<0:
            raise ValueError("signed spectral weight")
        w=sum(map(F,weights))
        second=sum(F(t)**2*F(p) for t,p in zip(times,weights,strict=True))
        moments.append((w,second))
    out={}
    for pct in MAXIMA:
        L=F(str(pct))/100
        lower,upper=I(3),I(3)
        for mass,u,(w,m2) in zip((y,x),frequencies,moments,strict=True):
            lower+=mass/(x+y)*(w-u*u*(L*L*m2/2))
            upper+=mass/(x+y)*w
        if lower.a<=0:
            raise ArithmeticError("cannot square")
        fast=G/(1-sum(fs))
        slow=G/(1-(1-L)*sum(fs))
        limits=I.raw((lower*lower*slow/16).a,(upper*upper*fast/16).b)
        q=I.raw(slow.a,fast.b)
        out[str(pct)]=dict(magnitude=[float(limits.low),float(limits.high)],
                          interval96=[limits.a,limits.b],passes=bands(limits),gr=bands(q),
                          heat=heat(masses,limits,[L*(1-L)]*2))
    return out


def evaluate(index,case):
    snapshot=STATES[index]
    val,z=h.a.exact(snapshot["state"])
    m=[z[k] for k in ("m1","m2")]
    radii=[z[k] for k in ("r1","r2")]
    f=[k*v for k,v in zip(K,feedback(*m,*radii),strict=True)]
    freq=[h.frequency(*pair) for pair in zip(m,radii,strict=True)]
    lag=[F(v,100) for v in RUNS[case]]
    physical=[F(1,20)]*2 if case in ("first","second") else lag
    spin=F(snapshot["spin"]) if case=="same" else 1-physical[0]
    if not sum(f).overlaps(val["feedback"]):
        raise ArithmeticError("feedback")
    g=val["G"]/(1-spin*sum(f))
    mobile=power(m,freq,lag)
    if abs(float(mobile.low)-direct(snapshot["state"],lag))>2.e-11:
        raise ArithmeticError("two implementations disagree")
    out=dict(transport=rate(g*mobile),frozen=rate(g*val["power"]),prompt=rate(g),
             spin=float(spin),physical_lag=list(map(float,physical)),
             effective_lag=list(map(float,lag)),power=float(mobile.low),old_power=float(val["power"].low),
             heat=heat(m,g*mobile,[l*spin for l in physical]))
    if case=="same":
        if abs(out["prompt"]["signed"]-snapshot["reference"])>1.e-9:
            raise ArithmeticError("GR calibration changed")
        out["bounds"]=continuous(val["G"],m,freq,f)
    return out


def score():
    data,ids=collect("j0651-transport-cases",GRID,lambda v:v["sources"]==SOURCE)
    log=io.StringIO()
    run=unittest.TextTestRunner(stream=log).run(unittest.defaultTestLoader.loadTestsFromName(
         __package__+".test_transport"))
    if not run.wasSuccessful():
        raise ValueError(log.getvalue()[-1600:])
    results={}
    for i,rec in enumerate(STATES):
        cases={key:data[i,key]["row"] for key in RUNS}
        bounds=cases["same"].pop("bounds")
        for key in ("first","second"):
            if cases[key]["prompt"]!=cases["both5"]["prompt"] or cases[key]["frozen"]!=cases["both5"]["frozen"]:
                raise ArithmeticError("non-isolated perturbation")
        for key in ("both1","both5","both10","both20"):
            lo,hi=bounds[key[4:]]["interval96"]
            a,b=cases[key]["transport"]["interval96"]
            if not lo<=a<=b<=hi:
                raise ArithmeticError("point escaped continuous bound")
        results[rec["name"]]=dict(inputs=rec,points=cases,bounds=bounds)
    summary={}
    for group in ("velocity","box","gemini"):
        subset=[z for k,z in results.items() if k.startswith(group+"/")]
        counts={}
        for case in RUNS:
            rows=[z["points"][case] for z in subset]
            counts[case]={law:{key:sum(row[law]["passes"][key] for row in rows)
                           for key in ("eclipses1","eclipses2","harmonic1","survey")}
                           for law in ("transport","prompt","frozen")}
            counts[case]["both_heat_and_clock"]=sum(
                min(row["heat"]["updated"])>=0 and row["transport"]["passes"]["eclipses1"]
                for row in rows)
        summary[group]=dict(n=len(subset),points=counts,guarantees={
            str(limit):{key:sum(z["bounds"][str(limit)]["passes"][key] for z in subset)
                       for key in ("eclipses1","eclipses2","survey")} for limit in MAXIMA})
    adverse=[v[law]["eleven"] for z in results.values() for v in z["points"].values()
             for law in ("transport","prompt","frozen")]
    if min(adverse)<=h.r.EC.THRESHOLD[11]:
        raise ArithmeticError("unexpected adverse reading")
    return dict(sources=SOURCE,tests=run.testsRun,inputs=ids,unit=U,
                adverse_min=min(adverse),counts=summary,results=results)


if __name__=="__main__":
    action,*args=sys.argv[1:]
    if action=="score":
        evidence("summary",score())
    elif action=="cases":
        params=dict(index=int(args[0]),case=args[1])
        evidence("reading",dict(parameters=params,sources=SOURCE,row=evaluate(**params)))
    verdict("diagnostic")
