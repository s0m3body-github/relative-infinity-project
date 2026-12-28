"""One frozen comparison. Range, source sign and strength are nuisance variables."""
import numpy as np


def rotate(x,delay):
    z=x[:,::2]+1j*x[:,1::2]
    z=z*np.exp(-.25j*np.arange(1,9)*delay)
    return np.stack((z.real,z.imag),axis=-1).reshape(x.shape)


def features(x,method):
    if method=="direct":
        return x
    z=x[:,::2]+1j*x[:,1::2]
    amp=np.abs(z)
    if method=="moduli":
        return amp
    if method!="both":
        raise ValueError("unknown reading")
    d=np.sum(amp**2,axis=1)
    scale=np.where(d>0,d,1.)
    products=[z[:,j-1]*z[:,k-1]*z[:,j+k-1].conj()/scale
              for j in range(1,5) for k in range(j,9-j)]
    out=np.column_stack(products)
    return np.column_stack((amp,out.real,out.imag))


def interpolate(table):
    # Four neighbouring integer separations. Shift the block at each end.
    q=np.arange(1025)/64
    left=np.clip(q.astype(int)-1,0,13)
    y=q-left
    w=np.stack([-(y-1)*(y-2)*(y-3),3*y*(y-2)*(y-3),
                -3*y*(y-1)*(y-3),y*(y-1)*(y-2)],axis=1)/6
    return np.einsum("ijk,ij->ik",table[left[:,None]+np.arange(4)],w)


def distances(bank,records):
    """Minimum squared Euclidean distances with direct recomputation at the minimizer."""
    ans=np.full(len(records),np.inf)
    sq=np.sum(records*records,axis=1)
    for begin in range(0,len(bank),1024):
        b=bank[begin:begin+1024]
        d=sq[:,None]+np.sum(b*b,axis=1)[None,:]-2*(records@b.T)
        closest=np.argmin(d,axis=1)
        ans=np.minimum(ans,np.sum((records-b[closest])**2,axis=1))
    return ans


def build(tables,choice):
    if choice=="old":
        return np.rint(interpolate(tables[8]))
    grids={k:interpolate(t) for k,t in tables.items()}
    y=np.vstack([((8-j)*grids[s*4]+j*grids[s*8])/8 for s in (-1,1) for j in range(9)])
    return np.rint(y)


def classify(banks,obs,method,delay=0.):
    if delay:
        obs=rotate(obs,delay)
    z=features(np.rint(obs*1e5),method)
    ds=np.column_stack([distances(features(b,method),z) for b in banks])
    # Values in squared detector units. Treat numerical ties conservatively.
    tol=1e-10*np.maximum(1.,np.max(ds,axis=1))
    pred=np.where(abs(ds[:,0]-ds[:,1])<=tol,-1,np.argmin(ds,axis=1))
    return pred, np.sqrt(ds[:,1])-np.sqrt(ds[:,0])
