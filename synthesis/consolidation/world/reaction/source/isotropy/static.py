"""Isolated effective inertia and stiffness using the compact mechanical force."""
from math import ceil,pi
import json
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import images as i, modes as m

HERE = i.HERE
NAME = "world-isotropy-static-run"
RECIPE = HERE.parents[5]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = ("static.py","test_static.py","calibration.md","image_results.json",
         "../rotation/flux/isolated/green.py","../rotation/flux/isolated/static.json")
SOURCES = {**i.SOURCES,**{v:sha(HERE/v) for v in FILES},"static":sha(RECIPE)}
SCALE = m.t.r.MASSES[0]*np.array([1.,m.t.OMEGA**2])
PLACES = ("pair","four","eight")
TOL = 1.e-10


def symbol(model,x,y,z):
    return sum(a*m.filter_axis(model,a,b,c)**2 for a,b,c in ((x,y,z),(y,x,z),(z,x,y)))


# The previous octant quadrature and periodic reference, with the selected symbol.
def infinite(model,radius,order):
    """Octant averages of 1/lambda and (exp(ik.d)-1)/lambda^2."""
    u,w = np.polynomial.legendre.leggauss(order)
    u,w = (u+1)/2,w/2
    m = radius+1
    angle = pi*np.outer(u,np.arange(m))
    a,b = np.empty((2,order,m,m))
    const = np.empty(order)
    weight = np.outer(w,w)
    for i,x in enumerate(u):
        # x is the largest of the three scaled wave numbers.
        p = 4*np.sin(.5*pi*x*u)**2
        lam = symbol(model,4*np.sin(.5*pi*x)**2,p[:,None],p[None,:])
        t = w[i]*x*x*weight/lam
        c = np.cos(x*angle)
        a[i] = c.T@t@c
        # The two subtractions precede integration, even near the singular point.
        t /= lam
        delta = -2*np.sin(.5*x*angle)**2
        b[i] = delta.T@t@c + (t.sum(axis=0)@delta)[None,:]
        const[i] = t.sum()
    def finish(v):
        return (np.cos(angle.T)@v.reshape(order,-1)).reshape(m,m,m)
    def cyclic(v):
        return v+v.transpose(1,2,0)+v.transpose(2,0,1)
    shift = (-2*np.sin(.5*angle.T)**2)@const
    return cyclic(finish(a)),cyclic(finish(b)+shift[:,None,None])


def periodic(model,radius,sites):
    """Exact finite Fourier sum with both uniform modes omitted."""
    if sites%2:
        raise ValueError(sites)
    p = 4*np.sin(pi*np.arange(sites//2+1)/sites)**2
    lam = symbol(model,*np.ix_(p,p,p))
    lam[0,0,0] = np.inf
    idx = np.arange(radius+1)%sites
    def transform(v):
        for i in range(3):
            v = np.fft.irfft(v,n=sites,axis=i).take(idx,axis=i)
        return v
    a = transform(1/lam)
    b = transform(1/lam**2)
    return a,b-b[0,0,0]


def cosine(v):
    size = 2*(len(v)-1)
    for axis in range(3):
        v = np.fft.hfft(v,n=size,axis=axis).take(np.arange(size//2+1),axis=axis)
    return v


def identity(model,kernels):
    # Multiplication on the mirrored box is exact on its unwrapped interior.
    r = len(kernels[0])-1
    p = 4*np.sin(.5*pi*np.arange(r+1)/r)**2
    L = symbol(model,*np.ix_(p,p,p))
    a,b = [cosine(cosine(v)*L)/(2*r)**3 for v in kernels]
    a[0,0,0] -= 1
    b -= kernels[0]
    return [float(np.max(abs(v[:-7,:-7,:-7]))) for v in (a,b)]


def modes(model,n,w,shape,N):
    lam,v = m.bank(model,N,w*N/n,shape,1,PLACES)
    return lam*(n/N)**2,{k:x*(n/N)**3 for k,x in v.items()}


def compact(model,n,w,shape,r):
    lam,v = modes(model,n,w,shape,2*r)
    return {k:x*lam**2 for k,x in v.items()}


def static(a,kernels,n):
    r = len(kernels[0])-1
    x,y,z,_ = m.t.indices(2*r)
    h1,h2 = [cosine(v)[x,y,z] for v in kernels]
    return {k:[float(q@h2/n**4),float(q@h1/n**2)] for k,q in a.items()}


def direct(model,n,w,shape,N):
    lam,v = modes(model,n,w,shape,N)
    return {k:[float(q.sum()),float(q@lam)] for k,q in v.items()}


def error(a,b):
    return max(float(max(abs(np.subtract(v,b[k]))/SCALE)) for k,v in a.items())


def run(key):
    if key=="tests":
        tests = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_static")
        z = unittest.TextTestRunner(verbosity=2).run(tests)
        return dict(ok=z.wasSuccessful(),tests=z.testsRun)
    model,n,w = key.split("-")
    n,w = int(n),int(w)
    r = 2*ceil(n/w)+24
    orders = (2*r+40,2*r+84)
    grids = [infinite(model,r,order) for order in orders]
    if n<=192:
        grids.append(periodic(model,r,n))
    errors = dict(zip(("inverse","square"),identity(model,grids[1])))
    rows = {}
    for shape in ("sphere","product"):
        a = compact(model,n,w,shape,r)
        z = [static(a,b,n) for b in grids]
        rows[shape] = z[1]
        errors["order_"+shape] = error(z[1],z[0])
        if n<=192:
            errors["periodic_"+shape] = error(z[2],direct(model,n,w,shape,n))
    return dict(rows=rows,orders=orders,errors=errors)


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    old = json.loads((HERE/FILES[-1]).read_bytes())
    tests = data["tests",]["row"]
    flags = [] if tests["ok"] and not old["flags"] else ["tests"]
    rows,maximum,orders = {},{},{}
    previous = 0
    for part in GRID["part"][1:]:
        def check(tag,value):
            maximum[tag] = max(maximum.get(tag,0.),float(value))
            if not np.isfinite(value) or value>TOL:
                flags.append([part,tag,float(value)])
        model,n,w = part.split("-")
        z = data[part,]["row"]
        orders[part] = z["orders"]
        for k,v in z["errors"].items():
            check(k,v)
        for shape,v in z["rows"].items():
            rows[part+"-"+shape] = v
            if model=="old":
                for pl in ("pair","four"):
                    ref = old["rows"].get(f"{n}-{w}-{shape}-{pl}-axis")
                    if ref is None:
                        continue
                    previous += 1
                    target = np.stack([ref["0"][x] for x in ("B","D")]).T
                    check("previous",np.max(abs((np.array([v["first"],v[pl]])-target)/SCALE)))
    if not previous:
        flags.append("missing old")
    return dict(sources=SOURCES,inputs=ids,tests=tests,flags=flags,maximum=maximum,orders=orders,
                previous=previous,rows=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        fail = not z.get("ok",True) or max(z.get("errors",{}).values(),default=0.)>TOL
    else:
        z = score()
        evidence("summary",z)
        fail = bool(z["flags"])
    verdict("gap" if fail else "diagnostic")
