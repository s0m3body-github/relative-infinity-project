"""Cross-check the new clock with positive oscillator energies and physical receivers."""
from itertools import product
import json
from math import ceil, floor, pi, tau
from pathlib import Path
import sys
import unittest
import numpy as np

from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import timing as t, lattice as m, neighbours

HERE = Path(__file__).parent
FILES = ("verification.md","verify_time.py","test_verify_time.py","time.json",
         "neighbours.json","timing.py","neighbours.py","lattice.py","emitter.py")
SOURCES = {k:sha(HERE/k) for k in FILES}
STENCILS = ("faces","middle")
GRID = dict(part=["tests",*(f"{key}-{n}-{b}" for key,n,b in
            product(STENCILS,t.e.RES,(*t.WIDTHS,"step","pulse")))])


def positive(name,n,b,sigma):
    dt = sigma/n
    w,lam,g = m.symbols(name,n)
    lam *= n*n
    g **= 2
    norm = g+g.swapaxes(0,1)+g.swapaxes(0,2)
    silent = norm<(1.e-12*n)**2
    norm[silent] = 1.
    g /= norm
    g **= 2
    S = g+g.swapaxes(0,1)+g.swapaxes(0,2)
    del norm,g
    w.fill(2.)
    w[[0,-1]] = 1.
    f = [m.drive(i*dt*b/4,"pulse")[0] for i in range(ceil(1/(b*dt))+1)]
    forcing = 8*pi*np.diff(np.pad(f,2),n=2)
    scale = (tau*b)**6/(10*b)*sum((c*k**3/128)**2 for k,c in enumerate((-56,28,-8,1),1))
    diagonal = other = missing = 0.
    # Work in short slabs so time stepping reuses the same cache.
    for i in range(0,len(w),5):
        cut = slice(i,i+5)
        z = lam[cut]
        op = 2-dt**2*z
        if np.min(op)<=-2:
            raise ArithmeticError("marginal or unstable")
        prev = np.zeros_like(z)
        now = prev.copy()
        for kick in forcing:
            nxt = op*now
            nxt -= prev
            nxt += kick
            prev,now = now,nxt
        v = (1-z*(dt/2)**2)*((now-prev)/dt)**2+z*((now+prev)/2)**2
        v *= w[cut,None,None]*w[None,:,None]*w[None,None,:]/(64*pi*scale)
        missing += float(v[silent[cut]].sum())
        v[silent[cut]] = 0.
        diagonal += float(np.sum(v*(1+S[cut])))/4
        other += float(np.sum(v*(3-S[cut])))/6
    return dict(diagonal=diagonal,off_diagonal=other,undefined=missing,
                signed_errors=[diagonal-1,other-1])


def station(name,n,sigma,shape):
    dt = sigma/n
    u,lap,grad = m.symbols(name,n)
    taps = m.readers(n,u,grad)
    op = 2-sigma**2*lap
    del lap,grad
    prev = np.zeros_like(op)
    now = prev.copy()
    times = [j/16 for j in range(1,9)]
    needed = {floor(t0/dt)+j for t0 in times for j in (-1,0,1,2)}
    measured = {}
    for j in range(max(needed)+1):
        if j in needed:
            measured[j] = np.array([[np.sum(now*v) for v in pair] for pair in taps])
        nxt = op*now
        nxt -= prev
        nxt += 2*tau*n*sigma**2*m.drive(j*dt,shape)[0]
        prev,now = now,nxt
    def reading(x,y):
        f,d = m.drive(x-m.R,shape)
        target = [f/m.R,-f/m.R**2-d/m.R]
        return dict(time=x,samples=y.tolist(),errors=((y-target)*[m.R,m.R**2]).tolist())
    trace,nearest = [],[]
    for x in times:
        a = floor(x/dt)
        z = x/dt-a
        knots = (-1,0,1,2)
        y = sum(measured[a+i]*np.prod([(z-j)/(i-j) for j in knots if j!=i]) for i in knots)
        trace.append(reading(x,y))
        j = round(x/dt)
        nearest.append(reading(j*dt,measured[j]))
    before = max(abs(v[0])*m.R for j in measured if j*dt<m.R for v in measured[j])
    return dict(trace=trace,nearest=nearest,strict_early=float(before))


def run(part):
    if part=="tests":
        s = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_verify_time")
        z = unittest.TextTestRunner().run(s)
        return dict(ok=z.wasSuccessful(),tests=z.testsRun)
    name,n,b = part.split("-")
    sigma = float(t.step2(name))**.5
    if b in ("step","pulse"):
        return station(name,int(n),sigma,b)
    return positive(name,int(n),int(b),sigma)


def score():
    data,ids = t.e.collect("world-check-time-run",GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    tests = rows.pop("tests")
    flags = [] if tests["ok"] else ["tests"]
    clocks = json.loads((HERE/"time.json").read_bytes())["grid"]
    initial = json.loads((HERE/"neighbours.json").read_bytes())["grid"]
    energy,stationary = {},{}
    for key,v in rows.items():
        name,n,b = key.split("-")
        if "trace" in v:
            old = neighbours.inspect(initial[f"{name}-{n}-2-{b}"])
            new = neighbours.inspect(v)
            nearest = [max(abs(q[j]) for p in v["nearest"] for q in p["errors"]) for j in (0,1)]
            stationary[key] = dict(prior=old,current=new,nearest=nearest,strict_early=v["strict_early"],
                                   larger=[k for k in new if new[k]>old[k]])
        else:
            before,prior = clocks[key]["base"],clocks[key]["matched"]
            err = max(abs(v[k]-prior[k]) for k in ("diagonal","off_diagonal"))
            conservative = max(map(abs,v["signed_errors"]))+v["undefined"]
            improved = conservative<max(map(abs,before["signed_errors"]))
            if err>5.e-7 or (int(n)>=256 and not improved):
                flags.append(key)
            energy[key] = dict(disagreement=err,improved=improved,error=conservative)
    return dict(inputs=ids,sources=SOURCES,flags=flags,tests=tests,grid=rows,
                maximum_disagreement=max(q["disagreement"] for q in energy.values()),
                energy=energy,stationary=stationary)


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
