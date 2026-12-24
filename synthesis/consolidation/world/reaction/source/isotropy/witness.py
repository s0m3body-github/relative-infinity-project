"""An algebraic angular root and rational stability bounds for longer reciprocal filters."""
from fractions import Fraction as F
from itertools import product,permutations
from math import comb
import json
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import certificate as k,extended as e

HERE = k.HERE
RECIPE = HERE.parents[5]/"rip_queue/recipes/world-isotropy-witness-run.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = ("witness.py","witness.md","extended_results.json","audit_results.json","test_witness.py")
SOURCES = {**e.SOURCES,**{z:sha(HERE/z) for z in FILES},"proof_source":sha(HERE/"certificate.py"),
           "witness":sha(RECIPE)}
RESULTS = json.loads((HERE/"extended_results.json").read_bytes())
EXTRA = [v for v in product(range(4),repeat=3) if sum(v)==3 and v[1]>=v[2]]
KEYS = [r for r in product(range(8),repeat=3) if 0<sum(r)<=7 and r[0]>=r[1]>=r[2]]


def inputs(key):
    v = [F(f"{u:.12f}") for u in RESULTS["rows"][key]["v"]]
    mean = "mean" in key
    return v[0]/10,v[2]/50 if mean else F(0),[u/640 for u in v[2+int(mean):]],v[1]/100


def vector(mode,b,y,h,d):
    return np.array([10*b,100*d,*([50*y] if mode=="mean" else []),*(640*z for z in h)],float)


def symbol(b,y,h,d):
    # Here k.mul composes monomials of p, not translations.
    x,v,w = [{tuple(int(i==j) for i in range(3)):F(1)} for j in range(3)]
    p = k.add((1,x),(1,v),(1,w))
    q = k.add(*[(1,k.mul(z,z)) for z in (x,v,w)])
    f = k.add((F(1),k.ONE),(-b,p),(F(1,24),x),(d,k.mul(p,p)),
              (-b/12-5*y/22,q),(-b/24-5*y/11,k.mul(p,x)),(F(3,640)+y/2,k.mul(x,x)))
    for (a,i,j),value in zip(EXTRA,h,strict=True):
        f[a,i,j] = f[a,j,i] = value
    wave = k.mul(x,f,f)
    lam = k.add(*[(1,{r[i:]+r[:i]:value for r,value in wave.items()}) for i in range(3)])
    return f,lam


def bonds(lam):
    return {r:-sum(c*(-1)**sum(r)*comb(a*2,a+r[0])*comb(b*2,b+r[1])*comb(d*2,d+r[2])
                   for (a,b,d),c in lam.items()) for r in KEYS}


def moments(coeff):
    out = dict.fromkeys(("sum","length","fourth","angle","six_a","six_b","dir_a","dir_b"),F(0))
    for r,value in coeff.items():
        val = value*(2**sum(i>0 for i in r))
        for x,y,z in set(permutations(r)):
            m = x*x+y*y+z*z
            t = x**4-3*x*x*y*y
            a = x**6-5*x**4*y*y
            b = x**4*y*y-3*x*x*y*y*z*z
            for tag,num,den in (("sum",m,6),("length",m*m,6),("fourth",t,6),("angle",t,6*m),
                                ("six_a",a,6),("six_b",b,6),("dir_a",a,6*m*m),("dir_b",b,6*m*m)):
                out[tag] += val*F(num,den)
    return out


def bernstein(poly,n):
    q = np.full((n+1,)*3,F(0),dtype=object)
    for r,v in poly.items():
        q[r] = v*4**sum(r)
    T = np.array([[F(comb(i,j),comb(n,j)) for j in range(n+1)] for i in range(n+1)])
    for i in range(3):
        q = np.moveaxis(np.tensordot(T,q,axes=(1,i)),0,i)
    return q


def split(q,axis):
    v = q.swapaxes(0,axis)
    l,r = [v[0]],[v[-1]]
    while len(v)>1:
        v = (v[1:]+v[:-1])/2
        l.append(v[0])
        r.append(v[-1])
    return np.stack(l).swapaxes(0,axis),np.stack(r[::-1]).swapaxes(0,axis)


def bound(q,threshold):
    # Strict upper bound, using the convex hull of each subdivided panel.
    stack = [(q,0)]
    count,depth,upper = 0,0,None
    while stack:
        v,t = stack.pop()
        hi = v.max()
        if hi<threshold or t==18 or count>3000:
            upper = hi if upper is None else max(upper,hi)
            count += 1
            depth = max(t,depth)
        else:
            stack.extend((child,t+1) for child in split(v,t%3))
    return upper,count,depth


def interpolate(a,b,c):
    return b,(c-a)/2,(c+a)/2-b


def evaluate(poly,x):
    a,b,c = poly
    return a+x*(b+x*c)


def certify(key):
    b,y,h,d0 = inputs(key)
    triples = [bonds(symbol(b,y,h,F(i))[1]) for i in (-1,0,1)]
    m = [moments(v) for v in triples]
    for v in m:
        assert v["sum"]==1 and v["length"]==40*b and v["fourth"]==0
        if not y:
            assert v["six_a"]==v["six_b"]==0
    equation = interpolate(*(v["angle"] for v in m))
    lo,hi = d0-F(1,10**8),d0+F(1,10**8)
    def derivative(x):
        return equation[1]+2*equation[2]*x
    if evaluate(equation,lo)*evaluate(equation,hi)>=0 or derivative(lo)*derivative(hi)<=0:
        return dict(ok=False,reason="bracket")
    for _ in range(90):
        mid = (lo+hi)/2
        if evaluate(equation,lo)*evaluate(equation,mid)<=0:
            hi = mid
        else:
            lo = mid
    mid = (lo+hi)/2
    lows = {}
    for r in KEYS:
        poly = interpolate(*(u[r] for u in triples))
        lows[r] = evaluate(poly,mid)-(hi-lo)/2*(abs(poly[1])+2*max(abs(lo),abs(hi))*abs(poly[2]))
    location = min(lows,key=lows.get)
    least = lows[location]
    sigma2 = 40*b/3
    lower,upper,panels = [],[],[]
    for x in (lo,hi):
        S,lam = symbol(b,y,h,x)
        v,n,i = bound(-bernstein(S,3),0)
        t,m0,j = bound(bernstein(lam,7),min(4/sigma2,F(4)))
        lower.append(-v)
        upper.append(t)
        panels.append([n,i,m0,j])
    ok = least>0 and min(lower)>0 and max(upper)*max(sigma2,F(1))<4
    check = moments(bonds(symbol(b,y,h,mid)[1]))
    return dict(ok=ok,b=str(b),y=str(y),h=list(map(str,h)),lo=str(lo),hi=str(hi),
                polynomial=list(map(str,equation)),minimum=float(least),where=location,
                lower=float(min(lower)),upper=float(max(upper)),clock_bound=float(sigma2*max(upper)),
                sigma2=float(sigma2),panels=panels,exact=list(map(str,(least,min(lower),max(upper)))),
                moments={k:float(v) for k,v in check.items()},
                count=sum(2**sum(i>0 for i in r)*len(set(permutations(r))) for r in KEYS))


def run(key):
    if key=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_witness")
        z = unittest.TextTestRunner(verbosity=2).run(suite)
        return dict(ok=z.wasSuccessful(),tests=z.testsRun)
    return certify(key)


def score():
    data,ids = collect("world-isotropy-witness-run",GRID,lambda z:z["sources"]==SOURCES)
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] and not RESULTS["flags"] else ["tests"]
    rows = {k:data[k,]["row"] for k in GRID["part"][1:]}
    failed = [k for k,z in rows.items() if not z["ok"]]
    if "3-full-2-0" in failed:
        flags.append("primary")
    return dict(sources=SOURCES,inputs=ids,tests=tests,flags=flags,failed=failed,rows=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        fail = not z["ok"]
    else:
        z = score()
        evidence("summary",z)
        fail = bool(z["flags"])
    verdict("gap" if fail else "diagnostic")
