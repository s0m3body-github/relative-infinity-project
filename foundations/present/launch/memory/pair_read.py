"""Give each reference the same physical hold as its signal, or break the match."""
from math import isqrt

import numpy as np

from .orbit import certified, encode


def projection(y,w):
    if np.any(abs(w)==0):
        raise ValueError("lost phase reference")
    return y*w.conjugate()/abs(w)


def observe(v,mismatch):
    j=np.arange(1,9)
    phase=-4096*j*(1+.001*j/8)/4
    reference=-4096*j*1.001/4 if mismatch else phase
    y=np.rint((v[::2]+1j*v[1::2])*1e5*np.exp(1j*phase))
    w=np.rint(64*np.exp(1j*reference))
    return projection(y,w),y


def radii(x):
    r2=x[...,::2]**2+x[...,1::2]**2
    if r2.dtype.kind!="i":
        return np.sqrt(r2)
    r=np.sqrt(r2).astype(np.int64)
    if np.any(r*r>r2) or np.any((r+1)**2<=r2):
        raise ArithmeticError("integer radius")
    return r


def minima(x,bank,integer):
    """Minimum squared distances using each prefix of phase references."""
    if integer:
        for a in (x,bank):
            if a.dtype!=np.int64 or a.min() < -200000 or a.max()>200000:
                raise ValueError("integer budget")
    m=(radii(bank)-radii(x))**2
    delta=(bank-x)**2
    phase=delta[:,::2]+delta[:,1::2]
    sums=np.column_stack((m.sum(axis=1),np.cumsum(phase-m,axis=1)))
    sums[:,1:]+=sums[:,:1]
    return sums.min(axis=0)


def budget(x,count,r):
    # Hundredths. Round the bound UP. With no references there is no phase term.
    base=200+2+6
    if count==0:
        return base
    strength=isqrt(sum(int(a)**2 for a in x[:2*count]))+1+2
    return base+(71*strength+100*r-72)//(100*r-71)


def decide(ds,margin):
    if certified(ds[0],ds[1],margin):
        return 0
    if certified(ds[1],ds[0],margin):
        return 1
    return -1


def read(v,banks):
    x=encode(v)
    square=np.array([minima(x,b,True) for b in banks]).T
    out=dict(square=square.tolist())
    for r in (16,64,256):
        out[str(r)]=[decide(d,2*budget(x,i,r)) for i,d in enumerate(square)]
    for mode in ("paired","broken"):
        y,_=observe(np.array(v,dtype=float),mode=="broken")
        z=np.column_stack((y.real,y.imag)).ravel()
        d=np.array([minima(z,b/100,False) for b in banks])
        tie=np.abs(d[1]-d[0])<=1e-10*np.maximum(1.,np.max(d,axis=0))
        out[mode]=np.where(tie,-1,np.argmin(d,axis=0)).tolist()
        out[mode+"_margin"]=(np.sqrt(d[1])-np.sqrt(d[0])).tolist()
    return out
