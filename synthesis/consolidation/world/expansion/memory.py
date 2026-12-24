"""Evaluate expanding, relaxing matter links against the original clock weights."""
from functools import lru_cache
from math import fsum
import numpy as np
from cosmology.expansion_rate.acoustic.recombination.supplies.local_clocks import records as c
from . import balance as b

DELAYS = (1.e4,1.e6,1.e8,4.e9)
AGES = (1e5,1e8,4e9)
MODELS = {"steady":0.,"flat":.3,"matter":1.}
TIMES = (1/365.25,.1,.5,.55,.6,.65,1.,10.,100.,1e3,1e4,1.8e4,2.e4,2.3e4,
         5e4,1e5,1e6,5e6,7e6,9e6,1e7,1e8,1e9)


def history(h,m,t):
    v = (1-m)**.5
    y = 1.5*h*t
    if not v:
        a = h/(1+y)
        return a,-1.5*a*a
    if not m:
        return h+0.*t,0.*t
    ch,sh = np.cosh(v*y),np.sinh(v*y)
    den = ch+sh/v
    return h*(ch+v*sh)/den,-1.5*m*h*h/den**2


@lru_cache(None)
def rule(n):
    x,w = np.polynomial.legendre.leggauss(n)
    return (x+1)/2,w/2


@lru_cache(None)
def dates(n):
    # Every optical observation receives its original signed weight.
    by_window = {}
    for row,w in c.weighted_rows():
        if int(row["optical"]):
            key = int(row["start"]),int(row["end"])
            by_window.setdefault(key,[]).append(w[0])
    if len(by_window)!=78:
        raise ArithmeticError("matched dates")
    u,q = rule(n)
    t = np.array([(start-58484+(end-start)*u)/365.25 for start,end in by_window])
    return t[:,:,None]*u,t*q,np.array([fsum(z) for z in by_window.values()])


def project(rate,n=8):
    times,weights,contrast = dates(n)
    return float(contrast@(((rate(times)@rule(n)[1])*weights).sum(axis=1)))


def points(T,tau,n):
    # Lookback coordinates preserve the short scales next to t=0.
    cuts = {0.,T}
    for factor in (.25,1.,4.,12.,24.,48.):
        cuts.add(max(0.,T-factor*tau))
        for u in DELAYS:
            cuts.add(min(T,factor*u))
    edges = np.array(sorted(cuts))
    span = np.diff(edges)[:,None]
    x,w = rule(n)
    return (edges[:-1,None]+span*x).ravel(),(span*w).ravel()


def simulate(h,m,T,tau,warm,n):
    Hstart = history(h,m,-T)[0]
    # Keep the budget comparison a native JSON boolean for all backgrounds.
    x0 = float(Hstart*tau) if warm else 0.
    # Split the memory kernel to resolve an initial transient on short links.
    x,w = rule(n)
    def state(t,derivative=False):
        t = np.asarray(t)
        L = np.minimum((T+t)/tau,48.)
        y = L[...,None]*x
        if not m and derivative:
            return (0. if warm else Hstart)*np.exp(-(T+t)/tau)
        drive = history(h,m,t[...,None]-tau*y)[int(derivative)]
        first = (0. if warm else Hstart) if derivative else x0
        return first*np.exp(-(T+t)/tau)+tau*L*((np.exp(-y)*drive)@w)
    lag,weight = points(T,tau,n)
    strain = state(-lag)
    W = float(weight@(strain*history(h,m,-lag)[0]))
    flow = weight*strain**2/tau
    Q = float(flow.sum())
    z = float(state(0.))
    stored = z*z/2
    total = W+x0*x0/2
    err = abs(total-stored-Q)/total
    heat,retained,escaped = [],[],[]
    for u in DELAYS:
        factor = lag/u
        inside = float(flow@np.exp(-factor))
        outside = float(flow@(-np.expm1(-factor)))
        heat.append(inside/u)
        retained.append(inside)
        escaped.append(outside)
        err = max(err,abs(total-stored-inside-outside)/total,abs(Q-inside-outside)/Q)
    rate = float(state(0.,True))
    err = max(err,abs(h-z/tau-rate)/h)
    optical = -project(lambda t:state(t,True),4 if n==24 else 8)
    return dict(x=z,rate=rate,d=z*z/tau,w=W,spent=total,strain=stored,Q=Q,
                heat=heat,retained=retained,escaped=escaped,optical=optical,error=err)


def refine(lo,hi,h):
    errors = [lo["error"],hi["error"]]
    for k in ("x","d","w","Q","spent","heat","escaped","retained"):
        ref = np.asarray(hi[k])
        if not np.all(np.isfinite(ref)) or np.any(ref<=0):
            raise ArithmeticError(k)
        errors.append(float(np.max(abs(ref-lo[k])/ref)))
    delta = abs(lo["optical"]-hi["optical"])
    errors.extend((abs(lo["rate"]-hi["rate"])/h,delta/h))
    return max(errors),delta


def evaluate(z):
    p = z["optical"] # s = -1
    clocks = {k:b.optical(p,-s) for k,s in (("slow",-1),("fast",1),("common",0))}
    era = b.optical(p,1.,b.RESULTS["clock"]["rows"]["all, instrument and era"])
    out = dict(clock=clocks,era=era,radius=b.radius(z["rate"]))
    powers = [b.power(d) for d in [z["d"],*z["heat"],0.]]
    out["TW"] = powers
    for name,B in (("strong",1.),("weak",1e-8)):
        amount = B*z["d"]
        def loss(v):
            d = v["data"]
            return b.r.compare(d["predicted"]-amount*1e14,[d["observed"]],v["band"])
        out[name] = dict(fractions=[b.fractions(z["d"],v,B) for v in powers],
                         budget=B*z["spent"]<=1.,D=amount,
                         solar={k:loss(v) for k,v in b.RESULTS["solar"]["rows"].items()})
    return out
