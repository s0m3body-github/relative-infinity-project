"""Mask and wavelength bounds for recorded light between the plotted vertices."""
from itertools import product
from math import pi
import json
import sys
import unittest

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import flux as f

HERE = f.HERE
FILES = ("aperture.py","test_aperture.py","aperture.md","flux_results.json")
SOURCES = f.SOURCES|{name:sha(HERE/name) for name in FILES}
OLD = json.loads((HERE/"flux_results.json").read_bytes())
assert OLD["sources"]==f.SOURCES and not OLD["flags"]
GRID = dict(part=["tests",*["_".join(t) for t in product(f.CAL,f.CAL,("64","128"))]])
R = 1.75


def curve(cal,zero,n):
    a,b,_ = f.samples(0,cal,zero)
    assert max(a[0][0],b[0][0])<=-R and min(a[0][-1],b[0][-1])>=R
    x = np.unique(np.clip(np.r_[a[0],b[0],np.arange(-int(R*n),int(R*n)+1)/n],-R,R))
    y = np.interp(x,*a)+np.interp(x,*b)
    k = np.flatnonzero(y[:-1]*y[1:]<0.)
    roots = x[k]-np.diff(x)[k]*y[k]/np.diff(y)[k]
    x = np.unique(np.r_[x,roots])
    u,v = np.interp(x,*a),np.interp(x,*b)
    assert np.diff(x).max()<=1/n+1.e-12
    return x,np.maximum(0.,(u+v)/2),(u-v)/2


def coefficients(x,s,d,freq,delta):
    z,w = f.rule(x,8)
    u,v = np.interp(z,x,s),np.interp(z,x,d)
    a = R*(w@u**2)
    b = np.sqrt(a*R*(w@v**2))
    basis = np.exp(1j*freq[:,None]*z)
    shape = (basis*basis)@(w*u*u)
    rhs = basis@(w*u*v)
    scale = w@(u*u)
    matrix = .5*np.array([[scale+shape.real,shape.imag],[shape.imag,scale-shape.real]]).transpose(2,0,1)
    lam = .5*(scale-abs(shape))
    assert min(lam)>delta*a
    co = np.linalg.solve(matrix,np.column_stack((rhs.real,rhs.imag))[:,:,None])[:,:,0]
    vis = np.linalg.norm(co,axis=1)
    err = delta*(b+a*vis)/(lam-delta*a)
    return dict(v=vis,upper=vis+err,minimum_eigenvalue=float(min(lam)),max_error=float(max(err)))


def sides(x,s,edges,k):
    z,w = f.rule(x,8)
    terms = w*np.interp(z,x,s)
    if k:
        terms = terms*np.exp(1j*k*z)
    cumul = np.r_[0.,terms.reshape(-1,8).sum(axis=1).cumsum()]
    def at(pos):
        i = np.searchsorted(x,pos)
        assert np.all(x[i]==pos)
        return cumul[i]
    return at(0.)-at(-edges),at(edges)-at(0.)


def run(k):
    if k=="tests":
        group = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_aperture")
        tests = unittest.TextTestRunner().run(group)
        return dict(ok=tests.wasSuccessful(),tests=tests.testsRun)
    cal,zero,density = k.split("_")
    n = int(density)
    x,s,d = curve(cal,zero,n)
    height = max(s)
    slope = max(abs(np.diff(s)/np.diff(x)))
    freq = np.linspace(2*pi/1.6,2*pi/1.4,n+1)
    step = freq[1]-freq[0]
    edges = np.arange(3*n//4,int(R*n)+1)/n
    settings = coefficients(x,s,d,freq,step/2)
    a,b = sides(x,s,edges,0.)
    constant = a[:,None]+b[None,:]
    cases = {f"{tag}/{r}":[] for tag,r in product(("centred","free"),(.75,1.))}
    norms = {}
    witness = {}
    for j,u in enumerate(freq):
        l,r = sides(x,s,edges,u)
        ratio = abs(l[:,None]+r[None,:])/constant
        for radius in (.75,1.):
            start = int((radius-.75)*n)
            for tag in ("centred","free"):
                if tag=="centred":
                    first = last = start+int(ratio.diagonal()[start:].argmax())
                else:
                    part = ratio[start:,start:]
                    i,h = np.unravel_index(part.argmax(),part.shape)
                    first,last = start+i,start+h
                key = f"{tag}/{radius}"
                rho = float(ratio[first,last])
                cases[key].append(rho)
                value = float(rho*settings["v"][j])
                if key not in witness or witness[key]["sample"]<value:
                    witness[key] = dict(sample=value,left=float(edges[first]),right=float(edges[last]),
                                        period=float(2*pi/u),local=float(settings["v"][j]))
                norms[key] = constant[start,start]
    for key,vals in cases.items():
        err = (2*slope+max(freq)*height)/(4*norms[key]*n*n)+step**2*R**2/8
        vis = settings["upper"]
        factors = np.maximum(vals[1:],vals[:-1])+err
        upper = max(factors*np.maximum(vis[1:],vis[:-1]))
        witness[key].update(upper=float(upper),mask_error=float(err),coefficient_error=settings["max_error"],
                            max_weight=float(max(factors)),minimum_local=float(f.PRIOR["lower95"]/max(factors)),
                            tail_upper=f.p.extreme(upper),tail_witness=f.p.extreme(witness[key]["sample"]),
                            eigenvalue=settings["minimum_eigenvalue"])
    return witness


def compare():
    data,digests = collect("world-trial-aperture-run",GRID,lambda q:q["sources"]==SOURCES)
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] else ["tests"]
    results = {}
    for cal,zero in product(f.CAL,f.CAL):
        key = cal+"_"+zero
        lo,hi = [data[key+"_"+n,]["row"] for n in ("64","128")]
        for case,q in hi.items():
            if not (lo[case]["sample"]-1.e-9<=q["sample"]<=q["upper"]<=lo[case]["upper"]+.00001):
                flags.append(key+"/"+case)
            if q["sample"]<f.PRIOR["lower95"]<=q["upper"]:
                flags.append(key+"/"+case+"/unresolved")
        results[key] = dict(coarse=lo,fine=hi)
    summary = {}
    for case in results["blue_blue"]["fine"]:
        values = {k:r["fine"][case] for k,r in results.items()}
        best = max(values,key=lambda k:values[k]["upper"])
        summary[case] = dict(largest=best,upper=values[best]["upper"],
            sample=max(r["sample"] for r in values.values()),
            passes=[k for k,q in values.items() if q["sample"]>=f.PRIOR["lower95"]],
            unresolved=[k for k,q in values.items() if q["sample"]<f.PRIOR["lower95"]<=q["upper"]])
    return dict(sources=SOURCES,inputs=digests,flags=flags,tests=tests,results=results,summary=summary)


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
