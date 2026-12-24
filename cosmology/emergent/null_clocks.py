"""Finite-amplitude positive log-mass histories with a transformed phase reference."""
from . import scheduled,slow_history as h,carrier as c,moment_response as m
from rip_queue.data import sha
from scipy.special import iv
from numba import njit
import numpy as np
from math import cos,exp


def primitive(p,A,k):
    total = iv(0,A)*p
    for j in range(1,17):
        total = total+(2*iv(j,A)/(k*j))*np.sin(j*k*p)
    return total


def transformed(x,angles,t,A,k):
    u,v = t+x,t-x
    U,V = primitive(u,A,k),primitive(v,A,k)
    X,T = (U-V)/2,(U+V)/2
    factors = np.exp(.5*A*np.cos(k*np.array([v,u])))
    return np.stack([c.profile(X,a,1.,1.)*np.exp(-1j*np.cos(a)*T)*factors for a in angles])


@njit
def advance(z,f,tmp,g,space,nu,amp,n,start,steps,taps):
    for j in range(start,start+steps):
        level = amp*cos(nu*(j+1)/n)
        for i in range(len(f)):
            g[i] = exp(space[i]*level)-1.
        h.prescribed(z,f,g,n,1,0,tmp)
        f[:] = g
        if (j+1)%(n//4)==0:
            for a in range(2):
                taps[(j+1)//(n//4),a] = z[a,0,len(f)//2]+z[a,1,len(f)//2]


def trial(key):
    pair,mode,amp,length,T,n = key.split("_")
    angles = m.PAIRS[pair]
    A,L,T,n = float(amp),int(length),int(T),int(n)
    k = 2*np.pi/T
    x = np.arange(-L*n//2,L*n//2)/n
    nu = 0. if mode=="static" else k
    wave = 0. if mode=="time" else 2*k if mode=="detuned" else k
    space = np.cos(wave*x)
    f = np.exp(A*space)-1.
    if mode in ("original","local","time"):
        z = np.stack([c.profile(x,a,1. if mode=="original" else np.exp(A),1.) for a in angles])
    else:
        z = transformed(x,angles,0.,A,wave)
    amount = np.sum(abs(z)**2,axis=(1,2))/n
    g,tmp = np.empty_like(f),np.empty_like(z)
    t = np.arange(4*T+1)/4
    taps = np.empty((len(t),2),complex)
    taps[0] = z[:,:,len(f)//2].sum(axis=1)
    errors = []
    for r in range(8):
        advance(z,f,tmp,g,space,nu,A,n,r*T*n//8,T*n//8,taps)
        if mode=="exact":
            ref = transformed(x,angles,(r+1)*T/8,A,k)
            errors.append(float(np.sqrt(np.sum(abs(z-ref)**2)/np.sum(abs(ref)**2))))
    w = np.cos(angles)
    phi = h.q.phase_trace(taps)/w[:,None]
    expected = primitive(t,A,k)
    def maximum(a):
        return float(np.max(np.abs(a)))
    gap = phi[1]-phi[0]
    rates = np.diff(phi,axis=1)*4
    return dict(phase=maximum(gap),end=float(gap[-1]),rate=maximum(np.diff(gap)*4),
        coarse_rate=maximum(np.diff(gap[::2])*2),modulation=maximum(rates[0]-1),
        common=maximum(phi-expected) if mode=="exact" else None,
        common_rate=maximum(rates-4*np.diff(expected)) if mode=="exact" else None,
        field=max(errors) if errors else None,samples=errors,minimum=float(np.min(abs(taps))),
        charge=maximum(np.sum(abs(z)**2,axis=(1,2))/n-amount),
        initial=maximum(amount-4*np.array(angles)),history=gap[::16].tolist())


def reduce(rows,flags):
    out = {}
    for key,v in rows.items():
        if "lost" in v:
            continue
        tag,n = key.rsplit("_",1)
        if v["charge"]>1.e-9 or v["initial"]>1.e-8 or v["minimum"]<1.e-6:
            flags.append(key)
        out.setdefault(tag,{})[n] = {k:v[k] for k in ("rate","phase","end","common","field","modulation")}
    for tag,group in out.items():
        data = [group[n] for n in ("24","48","96","192") if n in group]
        if len(data)>=2:
            a,b = data[-2:]
            group["change"] = {k:abs(x-a[k]) for k,x in b.items() if x is not None}
            group["ratio"] = {k:a[k]/x for k,x in b.items() if x}
    return dict(groups=out)


if __name__=="__main__":
    scheduled.study("null","null_clocks",{**h.q.SOURCES,
        **{k:sha(scheduled.AREA/k) for k in ("moment_forecast.md","moment_response.md",
        "moment_response.py","moment_response_results.json","slow_history.py")}},trial,reduce)
