"""Audit the archived drive comparisons and evaluate the low-wave-number terms."""
import json
from math import pi,tau
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from . import smooth as d

B = d.s.c.ALPHA+1/24


def terms(c):
    s2,s3,s4 = (sum(c**i) for i in (2,3,4))
    x,y,z = c
    def shift(p):
        return sum((k+i*j)*(i**p+j**p) for i,j,k in ((x,y,z),(y,z,x),(z,x,y)))
    U = (5/6)*(B*(s3-s2*s2)/12-3*(s4-s2*s3)/320)
    return (5*s2-3)/12,shift(1)/12,shift(2)/64,U,B**2+B*s2/4-3*s3/320


def angular(m):
    u,w = np.polynomial.legendre.leggauss(m)
    phi = tau*np.arange(4*m)/(4*m)
    z = u[:,None]**2+0*phi
    c = np.array([(1-z)*np.cos(phi)**2,(1-z)*np.sin(phi)**2,z])
    v,two,four,gradient,lam = terms(c)
    return np.array([w@x.mean(axis=1)/2 for x in (v,two,four,gradient,v*lam)])


def integrate(width,inv,order,cut):
    # Centre the even pulse before differentiating its real Fourier transform.
    u,w = np.polynomial.legendre.leggauss(order)
    r,wt = (1+u)/2,w/2
    k = (tau*inv*cut)*r
    rad = wt*r**2*(1-r*r)**3
    F = np.sinc(np.outer(k,r)/(width*pi))@(rad/rad.sum())
    t = r/(2*inv)
    a = wt*np.cos(.5*pi*r)**4/inv
    H = np.cos(np.outer(k,t))@a
    Hp = -np.sin(np.outer(k,t))@(a*t)
    weight = wt*F**2*k**6
    factor = .4*(weight@H**2)
    _,two,four,g,l = angular(12)
    p2 = (weight@(k**2*H**2))/factor
    p4 = (weight@(k**4*H**2))/factor
    deriv = (weight@(k**5*H*Hp))/factor
    return np.array([two*p2,four*p4,g*p4,l*(2*p4+deriv)])


def run():
    from .test_leading import Expansion
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(Expansion)
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    raw = json.loads((d.HERE/"smooth_results.json").read_bytes())
    checks = json.loads((d.HERE/"checks.json").read_bytes())
    changed = sorted(k for k in set(raw["sources"])|set(d.SOURCES)
                     if raw["sources"].get(k)!=d.SOURCES.get(k))
    flags = []
    if (changed!=["test_smooth.py"] or raw["flags"]!=["parent"] or raw["tests"]["ok"]
            or d.EXACT["flags"] or len(raw["inputs"])!=len(d.GRID["part"])
            or not checks["ok"] or not result.wasSuccessful()):
        flags.append("verification")
    maximum = dict(raw["maximum"],body=0.)
    factors = {}
    for w in (16,32):
        for inv in (8,16):
            vals = [integrate(w,inv,m,t) for m,t in ((160,16),(160,24),(224,24))]
            factors[f"{w}-{inv}"] = [v.tolist() for v in vals]
    comparisons = {}
    for key,cases in raw["rows"].items():
        n,step,w,shape,pl = key.split("-")
        for tag,z in cases.items():
            maximum["body"] = max(maximum["body"],abs(z[3]))
            if not np.isfinite(z).all() or min(z[:2])<=0:
                flags.append([key,tag])
            if shape=="sphere" and tag!="spike":
                v = factors[w+"-"+tag][-1]
                estimate = v[0]/int(n)**2 if pl=="pair" else sum(v[1:])/int(n)**4
                comparisons[key+"-"+tag] = [z[-1],estimate,z[-1]/estimate]
    if max(maximum.values())>1.e-10:
        flags.append("residual")
    return dict(flags=flags,changed=changed,tests=checks,extra=result.testsRun,
                maximum=maximum,coefficients=angular(12).tolist(),factors=factors,rows=comparisons,
                sources={k:sha(d.HERE/k) for k in ("leading.py","leading.md","test_leading.py",
                          "smooth_results.json","checks.json","test_smooth.py")})


if __name__=="__main__":
    z = run()
    evidence("summary",z)
    verdict("gap" if z["flags"] else "diagnostic")
