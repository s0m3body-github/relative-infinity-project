"""Bound an arbitrary centred input density times detector acceptance."""
from math import erfc, exp, log, pi, sqrt
from pathlib import Path
import json
import sys
import unittest
import numpy as np
from scipy.special import ndtr
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from .. import count

HERE = Path(__file__).parent
K = count.q.phase.K
PROFILES = {"low":(256,4096,32),"high":(768,8192,64)}
GRID = dict(part=["tests",*(f"{r}_{i}" for r,(_,_,n) in PROFILES.items() for i in range(n))])
SOURCES = {k:sha(HERE/k) for k in ("envelope.py","test_envelope.py","envelope.md")}|{
    k:sha(HERE.parent/k) for k in ("count_results.json","count.py","pulse.py","figure35.json")}
ORDERS = (16,30,60,90)


def enclose(v,area,fwhm,steps):
    sigma = fwhm*1.e-6/sqrt(8*log(2))
    h = 12*sigma/steps
    d = K*.001*v
    a,b = np.ones_like(v,dtype=complex),np.zeros_like(v,dtype=complex)
    tail = erfc(6/sqrt(2))
    peak = area/(sqrt(2*pi)*sigma*(1-tail))
    for omega in np.diff(ndtr(np.linspace(-6,6,steps+1)))*area/(h*(1-tail)):
        f = np.hypot(d,omega)
        s = .5*h*np.sinc(f*h/(2*pi))
        u = np.cos(f*h/2)+1j*s*d
        t = -1j*s*omega
        a,b = u*a+t*b,t*a+u.conj()*b
    assert np.max(abs(abs(a)**2+abs(b)**2-1))<1.e-9
    p = abs(b)**2
    err = abs(d)*h*h*peak/4+2*area*tail+1.e-9
    interp = (K*.001*12*sigma*np.diff(v))**2/8
    return (np.maximum(0.,np.minimum((p-err)[:-1],(p-err)[1:])-interp),
            np.minimum(1.,np.maximum((p+err)[:-1],(p+err)[1:])+interp))


def balance(lower,upper):
    lo = 1-4*np.maximum(abs(lower-.5),abs(upper-.5))**2
    hi = np.where((lower<=.5)&(upper>=.5),1.,1-4*np.minimum(abs(lower-.5),abs(upper-.5))**2)
    return lo,hi


def ratios(a,b):
    return np.cumsum(a)/np.cumsum(b)


def run(k):
    if k=="tests":
        s = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_envelope")
        x = unittest.TextTestRunner().run(s)
        return dict(ok=x.wasSuccessful(),tests=x.testsRun)
    r,i = k.split("_")
    steps,density,n = PROFILES[r]
    length = 16*density//n
    v = (int(i)*length+np.arange(length+1))/density
    return dict(bins=np.array([enclose(v,a,w,steps) for a,w in
                    ((pi,300),(pi,60),(pi/2,30))]).tolist())


def evaluate(raw,density,pts):
    (u,U),(q,Q),p = raw
    assert len(u)==16*density and u[0]*q[0]>0
    bal,BAL = balance(*p)
    v = np.arange(1,len(u)+1)/density
    c2,n2 = pts["2"]["contrast"],pts["2"]["count"]
    floor = 2*c2["low"]-c2["value"]-.001
    denom = 2*n2["low"]-1.005*n2["value"]
    out = {}
    for n in ORDERS:
        r = pts[str(n)]
        ratio = ratios(u*q**(n-1),U*Q)
        moment = ratios(v**2*U*Q**(n-1)*BAL,u*q**(n-1)*bal)
        upper = 2*r["count"]["high"]-.995*r["count"]["value"]
        data = {}
        for life in (55,65,75,85,95):
            lower = float(min(ratio))*exp(-(n-2)/life)*floor
            data[life] = dict(minimum=lower,excess=lower-upper,floating_excess=lower-upper/denom)
        sig = sqrt(max(moment))
        first = sqrt(2*(1-exp(-.5)))*1.e9/(n*K/2*sig)
        lim = 2*r["time"]["high"]-r["time"]["value"] if "time" in r else None
        out[n] = dict(ratio=float(min(ratio)),max_rms=sig,earliest_us=first,
                      timing_band_high_us=lim,timing_gap_us=first-lim if lim else None,
                      count_band_high=upper,loss=data,
                      at_support={a:float(min(ratio[:a*density])) for a in (1,2,4,8,16)})
    return dict(orders=out,C2_min=floor,N2_min=denom)


def score():
    data,ids = collect("world-camera-envelope-run",GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    tests = rows.pop("tests")
    flags = [] if tests["ok"] else ["tests"]
    pts = json.loads((HERE.parent/"count_results.json").read_bytes())["observations"]
    summary = {}
    for r,(_,density,n) in PROFILES.items():
        bins = np.concatenate([np.asarray(rows[f"{r}_{i}"]["bins"]) for i in range(n)],axis=2)
        assert np.all(bins[:,0]<=bins[:,1])
        summary[r] = evaluate(bins,density,pts)
    for n in ORDERS:
        if summary["high"]["orders"][n]["ratio"]<summary["low"]["orders"][n]["ratio"]-1.e-8:
            flags.append(n)
    return dict(inputs=ids,sources=SOURCES,grid=GRID,profiles=PROFILES,flags=flags,tests=tests,results=summary)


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
