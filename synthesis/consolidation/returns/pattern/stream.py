"""Single-threaded update for all queue hosts using the common pinned Numba runtime."""
import os
os.environ.setdefault("NUMBA_NUM_THREADS","1")
import numpy as np
from numba import njit


@njit(inline="always")
def mix(a,b,h,e):
    t = h*(1.-e*(a.real*b.real+a.imag*b.imag))
    c,s = np.cos(t),-1j*np.sin(t)
    return c*a+s*b,c*b+s*a


@njit(inline="always")
def phase(a,b,q):
    if q!=0.:
        x = q*(b.real*b.real+b.imag*b.imag)
        y = q*(a.real*a.real+a.imag*a.imag)
        a *= np.cos(x)+1j*np.sin(x)
        b *= np.cos(y)+1j*np.sin(y)
    return a,b


@njit
def evolve(z,n,e,count,radius):
    tmp = np.zeros_like(z)
    mid = z.shape[1]//2
    h = .5/n
    scalar = max(e,0.)
    cross = 0. if e<0. else (1-e)*h
    for tick in range(count):
        r = min(mid-1,radius+tick)
        for i in range(mid-r,mid+r+1):
            a,b = phase(z[0,i],z[1,i],cross)
            tmp[0,i+1],tmp[1,i-1] = mix(a,b,h,scalar)
        for i in range(mid-r-1,mid+r+2):
            a,b = mix(tmp[0,i],tmp[1,i],h,scalar)
            z[0,i],z[1,i] = phase(a,b,cross)
