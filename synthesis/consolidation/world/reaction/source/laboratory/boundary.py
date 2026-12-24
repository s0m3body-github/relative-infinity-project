"""Remove remote image forces by adding smooth differences on successively larger boxes."""
from functools import lru_cache
import numpy as np
from scipy.sparse import csr_matrix
from . import field


@lru_cache(maxsize=32)
def matrix(source,target,size,odd):
    x = np.arange(target)/2
    taps = x.astype(int)[:,None]+np.arange(1-size//2,1+size//2)
    if abs(taps).max()>=source:
        raise ValueError("insufficient guard sites")
    rows,cols,data = [],[],[]
    for i in range(size):
        w = np.ones_like(x)
        for j in range(size):
            if j!=i:
                w *= (x-taps[:,j])/(i-j)
        r = taps[:,i]
        if odd:
            w *= np.where(r<0,-1.,1.)
        keep = w!=0
        data.extend(w[keep])
        rows.extend(np.flatnonzero(keep))
        cols.extend(abs(r[keep]))
    return csr_matrix((data,(rows,cols)),shape=(target,source))


def half(grid,target,size,scalar=False):
    for j in range(3):
        q = np.moveaxis(grid,j,0)
        m = matrix(q.shape[0],target,size,j==0 and not scalar)
        out = m@q.reshape(q.shape[0],-1)
        grid = np.moveaxis(out.reshape((target,*q.shape[1:])),0,j)
    return grid


def isolated(n,kind="common",levels=6,size=8,limit=158,scalar=False):
    if n%2 or n<limit+size+2:
        raise ValueError("box too small")
    first = field.kernel(n,kind,scalar)
    base = first[:limit,:limit,:limit].copy()
    if not levels:
        return base
    k = n//2
    image = first[:k,:k,:k].copy()
    del first
    image -= field.kernel(k,kind,scalar)
    # The potential scales as 1/h. Add the constant part of its remaining tail.
    scale = 2 if scalar else 4
    q = image+image[0,0,0] if scalar else image
    for _ in range(levels-1):
        q = image+half(q,k,size,scalar)/scale
    return base+half(q,limit,size,scalar)/scale
