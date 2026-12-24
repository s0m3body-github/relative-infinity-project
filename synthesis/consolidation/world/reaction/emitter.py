"""Driven quadrupole stress and wave energy on the static lattice."""
from itertools import product
from math import pi, sin, tau
from pathlib import Path
import sys
import unittest

import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import lattice as m

HERE = Path(__file__).parent
FILES = ("propagation.md","lattice.md","emitter.py","lattice.py","test_emitter.py")
SOURCES = {k:sha(HERE/k) for k in FILES}
RES = (64,128,256,384)
GRID = dict(part=["tests",*(f"{key}-{n}-{a}-{b}" for key,n,a,b in
             product(m.TABLES,RES,(2,3),(4,8)))])


def conservation(name):
    """Check all four source equations on a signed spatial grid, cell units."""
    R = np.zeros((11,)*3)
    R[5,5,5] = 1.
    X = np.array([[1.,-2.,3.],[-2.,-3.,1.],[3.,1.,2.]])
    def grad(u):
        z = np.zeros((3,)+u.shape)
        for d,s,w in m.offsets(name):
            z += ((3*float(w)/s)*np.array(d))[:,None,None,None]*np.roll(u,tuple(-v for v in d),axis=(0,1,2))
        return z
    def div(v):
        return sum(grad(y)[i] for i,y in enumerate(v))
    D = np.einsum("ij,jabc->iabc",X,grad(R))
    H = div(D)
    prev = np.zeros_like(R)
    old = np.zeros_like(D)
    f = df = 0.
    err = missing = 0.
    for value in (0.,1.,3.,-4.,2.,0.,0.,0.):
        d = value-f
        charge = value*H/2
        flux = -d*D/2
        stress = (d-df)*X[:,:,None,None,None]*R/2
        err = max(err,np.max(abs(charge-prev+div(flux))),
                  np.max(abs(flux-old+np.array([div(z) for z in stress]))))
        missing = max(missing,np.max(abs(charge-prev)))
        prev,old,f,df = charge,flux,value,d
    return dict(defect=float(err),missing=float(missing))


def transform(cosine,f):
    """Real centered Fourier sum via the Chebyshev recurrence."""
    half = len(f)//2
    x = 2*cosine
    b = np.zeros_like(x)
    c = b.copy()
    for j in range(half,0,-1):
        a = x*b
        a -= c
        a += 2*f[half-j]
        c,b = b,a
    return cosine*b-c+f[half]


def driven(lam,w,dt,f,scale):
    """Integrate each oscillator independently, including start and stop."""
    prev = np.zeros_like(lam)
    now = prev.copy()
    work = worst = 0.
    for z in np.diff(np.pad(f,2),n=2)/dt**2:
        force = 8*pi*z
        new = 2*now-prev+dt**2*(force-lam*now)
        energy = np.sum(w*(((new-now)/dt)**2+lam*new*now))/(64*pi*scale)
        work += np.sum(w*force*(new-prev))/(64*pi*scale)
        worst = max(worst,abs(energy-work))
        prev,now = now,new
    return float(energy),float(worst)


def emit(name,n,a,b,check=False):
    dt = 1/(n*a)
    count = n*a//b
    if n*a!=b*count or count%2:
        raise ValueError("unresolved pulse")
    f = np.array([sin(pi*j/count)**8 for j in range(count+1)])
    f[0] = f[-1] = 0
    # Analytic integral of F''' squared divided by five.
    scale = (tau*b)**6/(10*b)*sum((c*k**3/128)**2 for k,c in enumerate((-56,28,-8,1),1))
    u,lam,g = m.symbols(name,n)
    lam *= n*n
    g **= 2
    norm = g+g.swapaxes(0,1)+g.swapaxes(0,2)
    silent = norm<(1.e-12*n)**2
    norm[silent] = 1.
    g /= norm
    g **= 2
    S = g+g.swapaxes(0,1)+g.swapaxes(0,2)
    del norm,g
    spectrum = transform(1-.5*dt**2*lam,f)
    spectrum *= lam
    spectrum **= 2
    spectrum *= pi*dt**2/scale
    w = np.full_like(u,2.)
    w[[0,-1]] = 1.
    weights = w[:,None,None]*w[None,:,None]*w[None,None,:]
    spectrum *= weights
    ambiguity = float(spectrum[silent].sum())
    spectrum[silent] = 0.
    # Average across permutations here. The full reciprocal cube is cubic.
    diagonal = float(np.sum(spectrum*(1+S))/4)
    other = float(np.sum(spectrum*(3-S))/6)
    result = dict(diagonal=diagonal,off_diagonal=other,undefined=ambiguity,
                  unprojected=float(spectrum.sum()),split=diagonal-other,
                  signed_errors=[diagonal-1,other-1],modes_undefined=int(weights[silent].sum()))
    if check:
        weights[silent] = 0.
        energy,balance = driven(lam,weights*(1+S)/4,dt,f,scale)
        result.update(balance=balance,recurrence=abs(energy-diagonal))
    return result


def run(part):
    if part=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_emitter")
        z = unittest.TextTestRunner().run(suite)
        return dict(ok=z.wasSuccessful(),tests=z.testsRun,controls={
            k:dict(**conservation(k),**emit(k,32,2,4,True)) for k in m.TABLES})
    name,n,a,b = part.split("-")
    return emit(name,int(n),int(a),int(b))


def score():
    data,ids = collect("world-emitter-run",GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    tests = rows.pop("tests")
    flags = [] if tests["ok"] else ["tests"]
    groups = {}
    for key,a,b in product(m.TABLES,(2,3),(4,8)):
        label = f"{key}-{a}-{b}"
        seq = [rows[f"{key}-{n}-{a}-{b}"] for n in RES]
        error = [max(abs(z) for z in row["signed_errors"])+row["undefined"] for row in seq]
        if error[-1]>=error[-2]:
            flags.append(label)
        groups[label] = dict(error=error,split=[x["split"] for x in seq],
                             ambiguity=[x["undefined"] for x in seq])
    return dict(sources=SOURCES,inputs=ids,flags=flags,tests=tests,groups=groups,
                resolutions=RES,grid=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        part = sys.argv[1]
        z = run(part)
        evidence("reading",dict(parameters=dict(part=part),sources=SOURCES,row=z))
        verdict("gap" if part=="tests" and not z["ok"] else "diagnostic")
    else:
        z = score()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
