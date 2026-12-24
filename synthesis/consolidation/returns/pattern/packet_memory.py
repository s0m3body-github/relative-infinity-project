"""What must a preparation label retain for one or more finite detectors?"""
from itertools import product
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import outgoing as o

TIMES = (0,1,2,4,8,16,32,64,100,200)
COMMON = [(a,a) for j in range(8) for a in (j,j+8,j+16,j+24)]
EXTRA = [(a,b) for a,b in product(range(0,32,4),repeat=2) if a!=b]
BLOCKS = [(k,COMMON[i:i+4]) for i in range(0,len(COMMON),4) for k in (3,2,5)]
BLOCKS += [(k,EXTRA[i:i+4]) for i in range(0,len(EXTRA),4) for k in (3,5)]
GRID = dict(block=[str(i) for i in range(len(BLOCKS))],law=["linear","0","1"],
            resolution=["16","32","64"])


def archive():
    return dict(code=sha(Path(__file__)),field=o.archive())


def prepare(x,n,k,a,b):
    def bump(x):
        f = np.zeros_like(x)
        use = abs(x)<4.
        f[use] = np.exp(-1/(1-(x[use]/4.)**2))
        return f
    core = bump(x)
    f = core.astype(complex)
    sites = {2:[12],3:[-12,12],5:[-24,-12,12,24]}[k]
    for pos in sites:
        phase = a if pos<0 else b
        f += np.sqrt(.5/len(sites))*np.exp(1j*np.pi*phase/16)*bump(x-pos)
    return np.sqrt(.8*n/np.dot(core,core))*np.array([f,f])


def record(x,n,z):
    y = np.sum(abs(z)**2,axis=0)
    def channel(lo,hi):
        w = y[(x>=lo)&(x<=hi)]
        return float((w.sum()-.5*(w[0]+w[-1]))/n*100/2.4)
    return [float(y.sum()/n*100/2.4),channel(-12,12),channel(-36,-12),channel(12,36)]


def run(block,law,resolution):
    n = int(resolution)
    k,states = BLOCKS[int(block)]
    x = o.g.m.grid(n,240)
    out = []
    for a,b in states:
        z = prepare(x,n,k,a,b)
        def totals():
            return {key:float(v.sum()/n) for key,v in o.fields(z,n,law).items()}
        initial = totals()
        values = []
        now = 0
        for t in TIMES:
            if t>now:
                o.advance(z,n,law,(t-now)*n,(now+28)*n+1)
            values.append(record(x,n,z))
            now = t
        out.append(dict(phases=[a,b],initial=initial,final=totals(),values=values,
                        edge=float(np.sum(abs(z[:,abs(x)>232])**2)/n)))
    return dict(parameters=dict(block=block,law=law,resolution=resolution),inputs=archive(),
                count=k,states=out,times=TIMES)


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
