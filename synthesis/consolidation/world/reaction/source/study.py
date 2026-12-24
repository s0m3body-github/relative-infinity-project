"""One grid for the local work, detector projections and force controls."""
from itertools import product
import json
from math import floor, tau
from pathlib import Path
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from .. import lattice as base, neighbours
from . import links as m

HERE = Path(__file__).parent
FILES = ("protocol.md","study.py","links.py","test_links.py","../lattice.py","../time.json",
         "../confirmation.json","../neighbours.py","../neighbours.json")
SOURCES = {k:sha(HERE/k) for k in FILES}
RES = (64,128,256,384)
STEPS = {"half":.5,"clock":(2/3)**.5}
GRID = dict(part=["tests",*(f"{k}-{n}-{b}-{a}" for k,n,b,a in
            product(m.KINDS,RES,(4,5,7,8),STEPS)),*(f"read-{n}-{b}-{a}" for n,b,a in
            product(RES,("step","pulse"),STEPS))])


def direct(n,dt,shape,end):
    y = np.zeros((n,)*3)
    prev = y.copy()
    for j in range(end):
        lap = sum(m.slope("common",m.slope("common",y,i,True),i,False) for i in range(3))
        prev,y = y,2*y-prev+(n*dt)**2*lap
        y[0,0,0] += 2*tau*(n*dt)**2*n*base.drive(j*dt,shape)[0]
    g = [n*m.slope("common",y,i,True) for i in range(3)]
    result = []
    for point in base.OBS:
        idx = np.array(point)*(n//16)
        av = high = 0.
        for i,k in enumerate(point):
            def pair(j):
                d = np.eye(3,dtype=int)[i]
                return (g[i][tuple(idx+j*d)]+g[i][tuple(idx-(j+1)*d)])/2
            av += k/3*pair(0)
            high += k/3*(9*pair(0)-pair(1))/8
        result.append([y[tuple(idx)],av,high])
    return np.array(result)


def station(n,sigma,shape,reader=None,alpha=m.PREVIOUS):
    dt = sigma/n
    u,g,lam = m.squares(n,alpha)
    if reader is None:
        c = np.cos(u[:,None,None]/2)
        a = base.readers(n,u,g*c)
        b = base.readers(n,u,g*(9*c-np.cos(1.5*u[:,None,None]))/8)
        taps = [(x,y,z[1]) for (x,y),z in zip(a,b)]
        keys = (("average",1),("cubic",2))
        del a,b
    else:
        taps = base.readers(n,u,reader(n,alpha))
        keys = (("moment",1),)
    op = 2-dt**2*lam
    del g,lam
    times = [j/16 for j in range(1,9)]
    needed = {floor(t/dt)+i for t in times for i in (-1,0,1,2)}
    measured = {}
    prev = np.zeros_like(op)
    now = prev.copy()
    for j in range(max(needed)+1):
        if j in needed:
            measured[j] = np.array([[np.sum(now*v) for v in group] for group in taps])
        nxt = op*now
        nxt -= prev
        nxt += 2*tau*n*sigma**2*base.drive(j*dt,shape)[0]
        prev,now = now,nxt
    def reading(x,y,j):
        f,d = base.drive(x-base.R,shape)
        target = [f/base.R,-f/base.R**2-d/base.R]
        v = y[:,[0,j]]
        return dict(time=x,samples=v.tolist(),errors=((v-target)*[base.R,base.R**2]).tolist())
    out = {}
    for key,j in keys:
        trace,nearest = [],[]
        for t in times:
            start = floor(t/dt)
            z = t/dt-start
            knots = (-1,0,1,2)
            y = sum(measured[start+i]*np.prod([(z-k)/(i-k) for k in knots if k!=i]) for i in knots)
            trace.append(reading(t,y,j))
            a = round(t/dt)
            nearest.append(reading(a*dt,measured[a],j))
        out[key] = dict(trace=trace,nearest=nearest)
    out["strict_early"] = float(max(abs(v[0])*base.R for j in measured if j*dt<base.R
                                    for v in measured[j]))
    return out


def checks():
    suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_links")
    z = unittest.TextTestRunner().run(suite)
    spatial = {}
    for key,shape in product(STEPS,("step","pulse")):
        dt = STEPS[key]/16
        j = round((5/16)/dt)
        f = station(16,STEPS[key],shape)
        pred = np.array([a+[b[1]] for a,b in zip(f["average"]["nearest"][4]["samples"],
                                                f["cubic"]["nearest"][4]["samples"])])
        spatial[f"{key}-{shape}"] = float(np.max(abs(pred-direct(16,dt,shape,j))))
    weights = m.stencil()
    return dict(ok=z.wasSuccessful(),tests=z.testsRun,spatial=spatial,
                continuity={k:m.conserve(k) for k in m.KINDS},
                stencil={str(d):str(w) for d,w in weights.items() if d[0]>=d[1]>=d[2]>=0},
                links=len(weights)-1,negative=sum(1 for d,v in weights.items() if any(d) and v<0))


def run(part):
    if part=="tests":
        return checks()
    kind,n,b,a = part.split("-")
    if kind=="read":
        return station(int(n),STEPS[a],b)
    return m.radiate(kind,int(n),int(b),STEPS[a])


def score():
    data,ids = collect("world-links-run",GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    tests = rows.pop("tests")
    flags = [] if tests["ok"] and max(tests["spatial"].values())<1.e-9 else ["tests"]
    clocks,prior,old = [json.loads((HERE.parent/x).read_bytes())["grid"]
                        for x in ("time.json","confirmation.json","neighbours.json")]
    replay,stations,energy = {},{},{}
    for key,v in rows.items():
        name,n,b,a = key.split("-")
        k = f"faces-{n}-{b}"
        if name=="read":
            control = prior[k] if a=="clock" else old[f"faces-{n}-2-{b}"]
            stations[key] = {s:neighbours.inspect(row) for s,row in
                             (("prior",control),("average",v["average"]),("cubic",v["cubic"]))}
            stations[key]["early"] = v["strict_early"]
            continue
        if name=="centre":
            before = prior[k] if a=="clock" else clocks[k]["base"]
            replay[key] = max(abs(x-before[j]) for x,j in zip(v["projected"],("diagonal","off_diagonal")))
            if replay[key]>5.e-7 or v["trace"]>=0:
                flags.append(key)
        if name=="mixed" and (v["trace"]<=0 or v["axis_shear"]>=0):
            flags.append(key)
        if name=="common" and max(v["max_mode_difference"],v["max_difference"],
                                  abs(v["trace"]),v["undefined"])>1.e-11:
            flags.append(key)
        energy[key] = max(map(abs,v["error"]))
    return dict(inputs=ids,sources=SOURCES,flags=flags,tests=tests,grid=rows,
                maximum_replay_difference=max(replay.values()),replay=replay,
                stationary=stations,energy=energy)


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
