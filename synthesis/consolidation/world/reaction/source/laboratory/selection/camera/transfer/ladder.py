"""Multistate Bragg calibration and pulse probabilities on the measured recoil ladder."""
from itertools import product
from math import log, pi, sqrt
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from ... import count, pulse

HERE = Path(__file__).parent
FILES = ("ladder.md","test_ladder.py","ladder.py","readout.py","split_results.json")
SOURCES = {k:sha(HERE/k) for k in FILES}|{k:sha(HERE.parent.parent/k) for k in
            ("pulse.py","count.py","figure35.json")}|{"phase.py":sha(pulse.phase.HERE/"phase.py")}
SHAPES = {"standard":1.,"short":1/sqrt(2),"long":sqrt(2)}
MODES = ("area","linked","maximum","short","long")
RES = {"lo":(3,1024,32),"hi":(5,2048,64),"time":(5,1024,64),"size":(3,2048,64)}
GROUPS = list(product(MODES,("lo","hi")))+[("maximum","time"),("maximum","size")]
CHUNKS = 12
CAL = dict(part=["tests",*SHAPES])
GRID = dict(part=[f"{k}_{r}_{i}" for k,r in GROUPS for i in range(CHUNKS)])
K = pulse.phase.K
RECOIL = pulse.phase.RECOIL


def evolve(d,dt,areas,x):
    n = d.shape[1]
    diag = np.exp(-.5j*dt*d)
    full = diag**2
    lam,V = np.linalg.eigh(.5*(np.eye(n,k=1)+np.eye(n,k=-1)))
    kicks = (V*np.exp(-1j*np.outer(areas,lam))[:,None,:])@V.T
    z = x*diag
    for b in kicks[:-1]:
        z = (z@b)*full
    return (z@kicks[-1])*diag


def kick(v,j,area,fwhm,m,steps,start):
    """Incident v in mm/s. Laser addresses the link j to j+1."""
    t = np.arange(-m,m+2)
    delta = (np.asarray(v)*.001-2*RECOIL*np.asarray(j)).reshape(-1,1)
    d = K*t*(delta+RECOIL*(t-1))
    x = np.zeros_like(d,dtype=complex)
    x[:,m+start] = 1.
    dt = 12*fwhm*1.e-6/(steps*sqrt(8*log(2)))
    f = np.exp(-.5*((np.arange(steps)+.5)*12/steps-6)**2)
    z = evolve(d,dt,f*(area/f.sum()),x)
    assert np.max(abs((abs(z)**2).sum(axis=1)-1))<5.e-10
    return z


def calibration(name):
    scale = SHAPES[name]
    def power(factor,width):
        z = kick([0.],0,pi*factor,width*scale,5,2048,0)[0]
        return abs(z[5])**2,abs(z[6])**2
    def maximum(w):
        a = minimize_scalar(lambda x:-power(x,w)[1],bounds=(.75,1.25),method="bounded",
                            options=dict(xatol=2.e-8))
        assert a.success and .75<a.x<1.25
        return float(a.x)
    def difference(x):
        a,b = power(x,30)
        return a-b
    h = brentq(difference,.35,.65,xtol=1.e-10)
    u,q = maximum(300),maximum(60)
    return dict(scale=scale,selector=u,full=q,half=h,
                selected=list(power(u,300)),transferred=list(power(q,60)),
                balanced=list(power(h,30)),linked=list(power(q/2,30)),
                original=[list(power(x,w)) for x,w in [(1.,300),(1.,60),(.5,30)]])


def setpoint(mode,cal):
    f = cal[mode if mode in ("short","long") else "standard"]
    if mode=="area":
        return 1.,1.,.5,1.
    return f["scale"],f["selector"],f["full"]/2 if mode=="linked" else f["half"],f["full"]


def velocities(res):
    rho = RES[res][2]
    v = np.concatenate((np.arange(4*rho)/rho,4+np.arange(3*rho+1)*4/rho))
    return np.r_[-v[:0:-1],v]


def pieces(v,mode,res,cal):
    m,steps,_ = RES[res]
    scale,u,h,q = setpoint(mode,cal)
    def propagate(area,w,j=0,start=0):
        return kick(v,j,area*pi,w*scale,m,steps,start)
    s = abs(propagate(u,300)[:,m+1])**2
    full = abs(propagate(q,60)[:,m+1])**2
    # Retain reciprocity as a numerical check on every bin.
    half = propagate(h,30)
    back = propagate(h,30,start=1)
    rev = float(max(abs(half[:,m+1]-back[:,m])))
    assert rev<1.e-9
    a,b,c = half[:,m],half[:,m+1],back[:,m+1]
    spectators = np.arange(1,45)[:,None]
    stay = abs(propagate(q,60,spectators)[:,m].reshape(44,len(v)))**2
    cumulative = np.cumprod(stay,axis=0)
    saved = [cumulative[n//2-2] for n in count.ORDERS[1:]]
    values = np.column_stack((v,s,full,a.real,a.imag,b.real,b.imag,c.real,c.imag,*saved))
    return dict(matrix=values.tolist(),reciprocity=rev)


def ports(a,b,c):
    d = 2*abs(a*b)**2
    r = 2*a*c*b.conjugate()**2
    return d,d+abs(a*c)**2+abs(b)**4,d,d+r


def contrast(d,t,z,g):
    # Difference between the two roots for extrema of the port fraction.
    a = t*t-abs(g)**2
    b = d*t-(z*g.conjugate()).real
    c = d*d-abs(z)**2
    assert a>0
    return float(2*sqrt(max(0.,b*b-a*c))/a)


def calibrated():
    rows,ids = collect("world-ladder-calibrate",CAL,lambda r:r["sources"]==SOURCES)
    return {k:x["row"] for (k,),x in rows.items()},ids


def run(k):
    if k=="tests":
        s = unittest.defaultTestLoader.loadTestsFromName(__package__+".test_ladder")
        x = unittest.TextTestRunner().run(s)
        return dict(ok=x.wasSuccessful(),tests=x.testsRun)
    if k in SHAPES:
        return calibration(k)
    mode,res,i = k.split("_")
    values,ids = calibrated()
    v = np.array_split(velocities(res),CHUNKS)[int(i)]
    return pieces(v,mode,res,values)|dict(calibration=values,parents=ids)


if __name__=="__main__":
    k = sys.argv[1]
    row = run(k)
    evidence("reading",dict(parameters=dict(part=k),sources=SOURCES,row=row))
    verdict("diagnostic" if row.get("ok",True) else "gap")
