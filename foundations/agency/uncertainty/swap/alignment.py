"""Distinguish two assignments of iid pairs of classical records."""
from fractions import Fraction as F
import numpy as np


def wiring(parts):
    perm = []
    for k in parts:
        start = len(perm)
        perm.extend(start+(i+1)%k for i in range(k))
    return perm


def overlap(table,parts):
    """Integer sum over both complete histories. Include every tie and zero."""
    perm = wiring(parts)
    m = len(perm)
    j = np.asarray(table,dtype=np.int64)
    r,s = j.shape
    total = int(j.sum())**m
    if total<1 or total>np.iinfo(np.int64).max or np.any(j<0):
        raise ValueError("outside enumeration budget")
    common = tie = under = other = 0
    size = (r*s)**m
    for start in range(0,size,65536):
        ids = np.arange(start,min(size,start+65536),dtype=np.int64)
        x,y = [],[]
        for _ in perm:
            ids,a = np.divmod(ids,r)
            ids,b = np.divmod(ids,s)
            x.append(a)
            y.append(b)
        left = np.ones_like(ids)
        right = left.copy()
        for i,k in enumerate(perm):
            left *= j[x[i],y[i]]
            right *= j[x[i],y[k]]
        common += int(np.minimum(left,right).sum())
        tie += int(left[left==right].sum())
        under += int(left[left<right].sum())
        other += int(right[left>right].sum())
    if common!=tie+under+other or under!=other:
        raise ArithmeticError("failure of symmetric orientation")
    return F(common,2*total),F(tie,total)


def direct(table,parts):
    return overlap(table,parts)[0]


def integral(table,parts,points=128):
    """Exact integral approximated on one period for powers of four and zeros."""
    j = np.asarray(table,dtype=float)
    k = np.log2(np.where(j==0,1,j))/2
    if not np.all(k==np.rint(k)):
        raise ValueError("non-periodic grid")
    t = 2*np.pi*np.arange(points)/points
    z = np.sqrt(j/j.sum())*np.exp(1j*t[:,None,None]*k)
    gram = z @ z.conj().transpose(0,2,1)
    lam = np.linalg.eigvalsh(gram)
    f = .75/(1.25-np.cos(t))
    for m in parts:
        f *= (lam**m).sum(axis=1)
    return float(f.mean()/2)
