"""Receive the staggered gradient by the first moments of its own differences."""
import json
from itertools import product
from pathlib import Path
import sys
import unittest
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from .. import lattice as base, neighbours
from . import links,study

HERE = Path(__file__).parent
FILES = ("links.py","study.py","instrument.py","test_instrument.py","instrument.md",
         "link_results.json","../lattice.py","../neighbours.py")
SOURCES = {k:sha(HERE/k) for k in FILES}
GRID = dict(part=["tests",*(f"read-{n}-{b}-{a}" for n,b,a in
            product(study.RES,("step","pulse"),study.STEPS))])


def gradient(n,alpha=links.PREVIOUS):
    u,p = links.axes(n)
    total = sum(p)
    s = [links.factor(v,total,alpha) for v in p]
    jac = s[0]**2-2*alpha*p[0]*s[0]-2*(alpha+1/24)*(p[1]*s[1]+p[2]*s[2])
    return n*np.sin(u[:,None,None])*jac


def first_moment(taps,i):
    impulse = np.zeros((16,)*3)
    for d,w in taps:
        impulse[tuple(-v for v in d)] += float(w)*d[i]/2
    return impulse


def frequency_error(impulse,i,g):
    f = np.fft.fftn(impulse)[:9,:9,:9]
    return float(np.max(abs(f-1j*g.swapaxes(i,0)/16)))


def old_error(i):
    v = first_moment(((d,6*w/s) for d,s,w in base.offsets("faces")),i)
    return frequency_error(v,i,base.symbols("faces",16)[2])


def crosscheck(i,alpha=links.PREVIOUS):
    target = first_moment(links.stencil(alpha).items(),i)
    u = np.zeros_like(target)
    u[0,0,0] = 1.
    observed = np.zeros_like(target)
    for j in range(3):
        g = links.slope("common",u,j,True,alpha)
        for pos in np.argwhere(g!=0):
            x = (pos+8)%16-8
            weight = -(x[i]+.5*(i==j))*g[tuple(pos)]
            observed += weight*np.roll(g,tuple(-x),axis=(0,1,2))
        if i==j:
            single = g.copy()
            only = sum(-(int((p[i]+8)%16)-8+.5)*single[tuple(p)]*
                       np.roll(single,tuple(-p),axis=(0,1,2)) for p in np.argwhere(single!=0))
    return dict(factor=float(np.max(abs(observed-target))),
                omitted=float(np.max(abs(only-target))),
                wave=frequency_error(target,i,gradient(16,alpha)))


def run(part):
    if part=="tests":
        suite = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_instrument")
        z = unittest.TextTestRunner().run(suite)
        return dict(ok=z.wasSuccessful(),tests=z.testsRun,check=[crosscheck(i) for i in range(3)],
                    prior=[old_error(i) for i in range(3)])
    _,n,shape,a = part.split("-")
    return study.station(int(n),study.STEPS[a],shape,gradient)["moment"]


def score():
    data,ids = collect("world-moment-run",GRID,lambda z:z["sources"]==SOURCES)
    rows = {k:v["row"] for (k,),v in data.items()}
    tests = rows.pop("tests")
    flags = [] if tests["ok"] else ["tests"]
    first = json.loads((HERE/"link_results.json").read_bytes())
    summary = {}
    for k,v in rows.items():
        before = first["stationary"][k]
        current = neighbours.inspect(v)
        reps = first["grid"][k]
        actual = dict(moment=v,average=reps["average"],cubic=reps["cubic"])
        tick = {label:max(abs(x[1]) for y in z["nearest"] for x in y["errors"])
                for label,z in actual.items()}
        diff = max(abs(a[0]-b[0]) for t in ("trace","nearest")
                   for r,s in zip(v[t],reps["average"][t])
                   for a,b in zip(r["samples"],s["samples"]))
        if diff>1.e-11:
            flags.append(k)
        larger = {label:[f for f in ("force","force_split","final_force") if current[f]>q[f]]
                  for label,q in before.items() if label!="early"}
        summary[k] = dict(moment=current,original=before,wave_change=diff,nearest=tick,larger=larger)
    return dict(inputs=ids,sources=SOURCES,grid=rows,flags=flags,tests=tests,summary=summary,
                max_change=max(v["wave_change"] for v in summary.values()))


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
