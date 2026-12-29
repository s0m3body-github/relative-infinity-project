"""Partial physical access. Keep the hidden Gram identity within a fixed visible word."""
from math import ceil,log2,sqrt
import numpy as np
from .meter import pointer,score,counts
from .hidden import limits


def tail(r,residual):
    mask = abs(2*np.arange(r+1)-r)>residual
    return min(1.,float(sum(counts(r)[mask])))


def bound(n,r,b):
    h = n-r
    if h>2*b:
        return float(limits(h,b)[0])
    far = tail(r,2*b-h)
    return (1-(1-1/sqrt(2))*far/2)**2


def access(n,r,b):
    h = n-r
    # Ignore all hidden bits if possible. Otherwise inspect just enough hidden
    # positions exactly to bound the unobserved remainder by midpoint guessing.
    read = max(h-2*b,0)
    width = b-ceil((h-read)/2)
    # There is no visible cat-state test when the visible block is empty.
    visible = score(r,pointer(width))["joint"] if r else 1.
    total = visible*(.5**read)
    upper = bound(n,r,b)
    # An upper bound with a permitted branchwise tail probability of one percent.
    overlap = 2*sqrt(.01*.99)
    loose = (overlap+(1-overlap)*float(limits(h,b)[0]) if h>2*b
             else (1-(1-sqrt((1+overlap)/2))*tail(r,2*b-h)/2)**2)
    err = max(0.,total-upper,upper-loose)
    return dict(flags=[] if err<1e-10 else ["access"],n=n,r=r,b=b,spare=2*b-h,
                width=width,sine=total,log_sine=log2(visible)-read,upper=upper,
                relaxed=loose,error=err)


def adversary(n,r,b):
    """Meter that deliberately violates the tempting cross-sector extension.

    Use a translated hidden Hamming ball, write a count from the visible word
    and noisy hidden word. Apply a phase depending on both available registers.
    """
    h = n-r
    approximate = min(b,h)
    d = 2**h
    words = np.arange(d)
    w = np.array([i.bit_count() for i in range(d)])
    root = np.array([1. if j<=approximate else 0. for j in w])
    root /= np.linalg.norm(root)
    base = root[words[:,None]^words]
    gram = base@base.T
    err = defect = 0.
    mu = np.zeros((d,n+1))
    for s in range(2**r):
        k = s.bit_count()
        psi = np.zeros((d,d,n+1))
        phase = 1-2*(s&words&1)
        psi[:,words,k+w] = base*phase
        mat = psi.reshape(d,-1)
        test = mat@mat.T
        err = max(err,float(np.max(abs(test-gram))))
        forbidden = abs(w[:,None]-w)>b
        if forbidden.any():
            err = max(err,float(np.max(abs(base[forbidden]))))
        mean = mat.mean(axis=0)
        err = max(err,abs(float(np.linalg.norm(2*mean-mat[-1]))-1))
        mu += mean.reshape(mu.shape)/2**r
        if s==1:
            # Compare s=1 with s=2 below (same visible count, opposite first bit).
            second = mat
        if s==2:
            cross = mat@second.T
            defect = float(np.max(abs(cross-cross[0,words[:,None]^words])))
    joint = float(np.sum(mu**2))
    err = max(err,joint-bound(n,r,b))
    return dict(n=n,r=r,b=b,error=err,cross=defect,joint=joint)
