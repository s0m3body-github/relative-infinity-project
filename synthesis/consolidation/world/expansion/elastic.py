"""Calibrate the energy of an imposed radial strain independently of the heat data."""
from math import pi
import sys
import unittest
import numpy as np
from scipy.linalg import solveh_banded
from rip_queue.science import evidence,verdict
from rip_queue.data import sha
from . import balance as b

r = b.r
NAME = "world-expansion-elastic-run"
RECIPE = r.ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=r.read(RECIPE)["parameters"]["part"]["choices"])
SOURCES = {**b.SOURCES,"elastic_grid":sha(RECIPE),**{p:sha(r.HERE/p) for p in
           ("prem.nd","elastic.md","test_elastic.py","elastic.py","memory_results.json")}}
R = b.EARTH["radius_m"]
V = 4*pi*R**3/3
M = b.EARTH["nominal_GM"]/b.G


def layers(mode,n):
    if mode not in ("speeds","moduli") or n<1:
        raise ValueError(mode)
    rows = []
    for line in (r.HERE/"prem.nd").read_text().splitlines():
        if line.strip() in ("mantle","inner-core","outer-core",""):
            continue
        d,p,t,rho,_,_ = map(float,line.split())
        rows.append([1-d*1000/R,rho*1000,p*1000,t*1000])
    x = np.array(rows[::-1])
    if x[0,0]!=0 or x[-1,0]!=1 or np.any(np.diff(x[:,0])<0):
        raise ValueError("depth")
    def mod(d,p,t):
        g = d*t*t
        return d,d*p*p-4*g/3,g
    if mode=="moduli":
        x[:,1:] = np.stack(mod(*x[:,1:].T),axis=1)
    j = np.flatnonzero(np.diff(x[:,0])>0)
    def interpolate(w):
        return x[j,None,:]+(x[j+1,None,:]-x[j,None,:])*w[None,:,None]
    s = np.append(interpolate(np.arange(n)/n)[:,:,0].ravel()**3,1.)
    a = interpolate((.5+np.arange(n))/n)[:,:,1:].reshape(-1,3)
    d,k,g = mod(*a.T) if mode=="speeds" else a.T
    if min(k)<=0 or min(g)!=0. or min(np.diff(s))<=0:
        raise ValueError("invalid shell")
    return s,d,k,g


def recursion(s,k,g):
    bulk = k[0]
    for p,K,G in zip(s[1:-1]/s[2:],k[1:],g[1:],strict=True):
        base = K+4*G/3
        bulk = K+p*(bulk-K)*base/(base+(1-p)*(bulk-K))
    return float(bulk)


def work(s,k,g,y,free=0.):
    z = np.insert(y-free,0,0.)
    return float(np.sum((k*np.diff(z*s)**2+4*g/3*s[:-1]*s[1:]*np.diff(z)**2)/np.diff(s)))


def minimum(s,k,g):
    a,d = s[:-1],s[1:]
    shear = (4*g/3)*a*d
    right = (k*d*d+shear)/(d-a)
    left = (k*a*a+shear)/(d-a)
    off = -(k*a*d+shear)/(d-a)
    diagonal = right[:-1]+left[1:]
    if not len(diagonal):
        return float(k[0]),np.ones(1)
    rhs = np.zeros_like(diagonal)
    rhs[-1] = -off[-1]
    if len(diagonal)==1:
        y = rhs/diagonal
    else:
        y = solveh_banded(np.array([diagonal,np.append(off[1:-1],0.)]),rhs,lower=True)
    y = np.append(y,1.)
    return work(s,k,g,y),y


def trial(mode,n):
    s,d,k,g = layers(mode,n)
    radial = recursion(s,k,g)
    energy,y = minimum(s,k,g)
    upper = float(k@np.diff(s))
    lower = float(1./((1/k)@np.diff(s)))
    if not lower<=radial<=upper:
        raise ArithmeticError("elastic bounds")
    errors = [abs(energy/radial-1),abs(recursion(s,k,0*g)/lower-1),
              work(s,k,g,np.ones_like(k),free=1.)/upper]
    moduli = dict(uniform=upper,radial=radial,fluid=lower)
    coeff = {k:9*V*v/(M*b.EARTH["c"]**2) for k,v in moduli.items()}
    return dict(b=coeff,K=moduli,mass_ratio=float((d@np.diff(s))*V/M),error=max(errors),
                cells=len(k),min_max=[float(y.min()),float(y.max())])


def run(key):
    if key=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_elastic")
        result = unittest.TextTestRunner(verbosity=2).run(suite)
        return dict(tests=result.testsRun,error=0. if result.wasSuccessful() else 1.)
    mode,n = key.split("-")
    return trial(mode,int(n))


def score():
    data,ids = r.collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    old = r.read(r.HERE/"memory_results.json")
    if old["flags"] or old["missed"]:
        raise ArithmeticError("earlier controls")
    rows = {k:v["row"] for (k,),v in data.items()}
    flags = [k for k,v in rows.items() if not 0<=v["error"]<1.e-8]
    limits,missed,changes = {},[],{}
    for mode in ("speeds","moduli"):
        z = rows[mode+"-256"]
        changes[mode] = max(abs(v/rows[mode+"-128"]["b"][k]-1) for k,v in z["b"].items())
        if changes[mode]>1.e-5 or abs(z["mass_ratio"]-1)>.01:
            flags.append(mode)
        for label,coeff in z["b"].items():
            key = mode+"-"+label
            levels = {k:b.power(h*h)*coeff*1.e6 for k,h in r.H.items()}
            for source,x in levels.items():
                if x>=10.:
                    missed.append([key,source,x])
            counts = {k:dict(total=0,prompt=0,delayed=0) for k in ("all","small")}
            maximum,peaks = {},{}
            for name,history in old["rows"].items():
                for tau,line in zip(old["times"],history,strict=True):
                    tw = [coeff*p for p in line[7]]
                    if tau==1. and tw[0]*1.e6>=10.:
                        missed.append([key,name,tw[0]*1.e6])
                    for tag,v in counts.items():
                        if tag=="small" and abs(line[0])>.001:
                            continue
                        v["total"] += 1
                        v["prompt"] += int(tw[0]>b.MAX_HEAT)
                        v["delayed"] += int(tw[-2]>b.MAX_HEAT)
                        if tw[0]>maximum.get(tag,-1.):
                            maximum[tag] = tw[0]
                            peaks[tag] = [name,tau,line[0]]
            limits[key] = dict(one_year_MW=levels,counts=counts,max_TW=maximum,peaks=peaks)
    return dict(sources=SOURCES,inputs=ids,flags=flags,missed=missed,changes=changes,rows=rows,limits=limits)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        fail = z["error"]>=1.e-8
    else:
        z = score()
        evidence("summary",z)
        fail = bool(z["flags"] or z["missed"])
    verdict("gap" if fail else "diagnostic")
