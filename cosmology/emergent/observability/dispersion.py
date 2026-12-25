"""Independent time and space refinement for the feedback-off energy diagnostic."""
import json
import sys
import unittest
from math import cos, sin, exp
import numpy as np
from numba import njit
from scipy import fft
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from synthesis.consolidation.shear.summarize import collect
from . import energy as e

AREA,r=e.AREA,e.r
RECIPE="observability-dispersion-run"
ALPHA,MU=r.e.q.ALPHA,r.e.q.MU


def factors(n,dt,lattice):
    k=2*np.pi*fft.fftfreq(192*n,1/n)
    w=abs(k[:96*n+1])
    if lattice:
        w=2*n*np.sin(.5*w/n)
    return (np.exp(-1j*dt*np.array([k,-k])),np.cos(dt*w),
            dt*np.sinc(dt*w/np.pi),-w*np.sin(dt*w))


def drift(a,prop):
    phase,co,sinc,neg=prop
    a.z[:]=fft.ifft(fft.fft(a.z)*phase,overwrite_x=True)
    H,V=fft.rfft(a.h[0]),fft.rfft(a.v[0])
    a.h[0]=fft.irfft(co*H+sinc*V,overwrite_x=True)
    a.v[0]=fft.irfft(co*V+neg*H,overwrite_x=True)


@njit
def kick(z,h,v,B,s,before):
    V=MU*MU*B*B
    for i in range(len(h)):
        m=exp(h[i])*B
        co,si=cos(s*m),complex(0.,-sin(s*m))
        weight=0.
        for j in range(2):
            u,w=z[j,0,i],z[j,1,i]
            if before:
                u,w=u*np.exp(1j*s*(w.real**2+w.imag**2)),w*np.exp(1j*s*(u.real**2+u.imag**2))
            weight+=2*(u.real*w.real+u.imag*w.imag)
            u,w=co*u+si*w,si*u+co*w
            if not before:
                u,w=u*np.exp(1j*s*(w.real**2+w.imag**2)),w*np.exp(1j*s*(u.real**2+u.imag**2))
            z[j,0,i],z[j,1,i]=u,w
        v[i]-=s*(V*h[i]+ALPHA*m*weight)


def advance(a,n,start,count,dt,lattice,prop=None):
    if prop is None:
        prop=factors(n,dt,lattice)
    sign=1 if dt>0 else -1
    t=start*abs(dt)
    for i in range(count):
        kick(a.z,a.h[0],a.v[0],np.cosh(t/384),dt*.5,True)
        drift(a,prop)
        t=(start+sign*(i+1))*abs(dt)
        kick(a.z,a.h[0],a.v[0],np.cosh(t/384),dt*.5,False)
    a.h[1].fill(np.log(np.cosh(t/384)))
    a.v[1].fill(np.tanh(t/384)/384)


def measure(a,n,lattice):
    f=e.flux.fields(a,n)
    fine,high=e.spectral(a,n)
    native=fine
    if lattice:
        h=a.h[0]
        k=2*np.pi*fft.rfftfreq(len(h),1/n)
        H=fft.rfft(h)
        power=2*abs(H)**2
        power[-1]*=.5
        native+=np.sum(((2*n*np.sin(.5*k/n))**2-k**2)*power)/(2*ALPHA*n*len(h))
    return np.array([f[0].sum()/n,fine,native]),f[7].sum()/n,high


def run(key,end=1536):
    mode,speed,n,b=key.split("_")
    speed,n,b=int(speed),int(n),int(b)
    lattice=mode=="grid"
    a=r.p.launch("AB","off",192,n,speed/10000)
    phase=r.geometry(192,n)
    pos=np.array([0.,20.])
    initial=np.sum(abs(a.z)**2,axis=(1,2))/n
    step=n*b
    prop=factors(n,1/step,lattice)
    E0,previous,_=measure(a,n,lattice)
    old=json.loads((AREA/"energy_results.json").read_bytes())["controls"].get(f"off_{speed}_{n}")
    target=old["first"]["t"] if old and old["first"] else None
    names=("old","simpson","spectral","native")
    first={k:None for k in names}
    peak=np.zeros(4)
    loss=trap=sim=0.
    log={}
    stop="horizon"
    last=0.
    for i in range(1,4*end+1):
        a0=(i-1)*(step//4)
        advance(a,n,a0,step//8,1/step,lattice,prop)
        mid=sum(e.work(a,n,i/4-.125)[:2])
        advance(a,n,a0+step//8,step//8,1/step,lattice,prop)
        try:
            q=r.centres(a,phase,192,pos)
        except ArithmeticError:
            stop="dispersion"
            break
        if max(abs(q-pos))>=.25:
            stop="speed"
            break
        pos=q
        gap=pos[1]-pos[0]
        if gap>=96 or gap<19.80:
            stop="antipode" if gap>=96 else "return"
            break
        E,W,high=measure(a,n,lattice)
        trap+=(previous+W)/8
        sim+=(previous+4*mid+W)/24
        previous=W
        residual=np.r_[E[0]-E0[0]-trap,E-E0-sim]
        frac=abs(residual/np.r_[E0[0],E0])
        if not np.all(np.isfinite(frac)):
            raise ArithmeticError("nonfinite ledger")
        peak=np.maximum(peak,frac)
        loss=max(loss,float(max(abs(np.sum(abs(a.z)**2,axis=(1,2))/n-initial))))
        last=i/4
        keep=last==target or i%256==0 or last in (748.25,926.75,927.,1104.75,1282.5)
        for k,f in zip(names,frac):
            if first[k] is None and f>.01:
                first[k]=last
                keep=True
        if keep or i==4*end:
            log[str(last)]=dict(gap=float(gap),high=high,work=float(sim),
                **dict(zip(names,residual.tolist())))
    return dict(stop=stop,first=first,peak=dict(zip(names,peak.tolist())),
                loss=loss,last=last,old_target=target,trace=log)


def report(rows):
    panels={}
    for key,v in rows.items():
        if "lost" in v:
            continue
        mode,speed,n,b=key.split("_")
        for t,reading in v["trace"].items():
            if float(t) not in (512.,748.25,926.75,1104.75,1282.5,1536.):
                continue
            data=panels.setdefault(speed+"_"+t,{})
            data[mode+"_"+n+"_"+b]=[reading[k] for k in ("old","simpson","spectral","native")]
    return panels


if __name__=="__main__":
    path=AREA.parents[2]/"rip_queue"/"recipes"/(RECIPE+".json")
    grid=dict(part=json.loads(path.read_bytes())["parameters"]["part"]["choices"])
    sources={**{k:sha(AREA/k) for k in ("dispersion.md","dispersion.py","test_dispersion.py",
             "energy.py","energy_results.json","../turn_flux.py","../ring_escape.py",
             "../turn_reverse.py","../scale_release.py","../field_fall.py")},"recipe":sha(path)}
    if len(sys.argv)>1:
        key=sys.argv[1]
        try:
            row=run(key)
            json.dumps(row,allow_nan=False)
        except (ValueError,ArithmeticError) as err:
            row=dict(lost=str(err))
        evidence("reading",dict(parameters=dict(part=key),sources=sources,row=row))
        verdict("gap" if "lost" in row or row["loss"]>1e-7 or row["first"]["old"] is not None
                or row["stop"] in ("antipode","dispersion","speed") else "diagnostic")
    else:
        jobs,inputs=collect(RECIPE,grid,lambda v:v["sources"]==sources)
        rows={k:jobs[k,]["row"] for k in grid["part"]}
        flags=[k for k,v in rows.items() if "lost" in v or v["loss"]>1e-7 or
               v["first"]["old"] is not None or v["stop"] in ("dispersion","speed","antipode")]
        tests=unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromNames(
            [__package__+".test_"+k for k in ("energy","dispersion")]+
            ["cosmology.emergent.test_"+k for k in ("turn_reverse","turn_flux","clock_forecast")]))
        if not tests.wasSuccessful():
            flags.append("tests")
        evidence("summary",dict(sources=sources,inputs=inputs,tests=tests.testsRun,flags=flags,
            failures=[str(v[0]) for v in tests.failures+tests.errors],rows=rows,panels=report(rows)))
        verdict("gap" if flags else "diagnostic")
