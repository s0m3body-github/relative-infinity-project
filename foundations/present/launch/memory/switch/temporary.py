"""Static sections of a track that change only the spring stiffness during transit."""
from dataclasses import dataclass
from functools import lru_cache

import numpy as np

from .crossing import J

FREQ=np.arange(1,9)/4


def lobe(r):
    y=4*r*(1-r)
    return y**4,16*y**3*(1-2*r)


@dataclass(frozen=True)
class Sections:
    matrices: np.ndarray

    def __post_init__(self):
        a=self.matrices
        if (a.ndim!=3 or a.shape[1:]!=(8,8) or len(a)==0 or not np.array_equal(a,a.transpose(0,2,1))
                or not np.linalg.norm(a)<1.):
            raise ValueError("unapproved springs")

    def coupling(self,x,u):
        m=len(self.matrices)
        s=u*m
        q=x[:,::2]
        if np.isscalar(s):
            i=min(int(s),m-1)
            w=q@self.matrices[i]
        else:
            i=np.minimum(s.astype(int),m-1)
            w=np.einsum("ni,nij->nj",q,self.matrices[i[:,0]])
        f,d=lobe(s-i)
        return w,f,m*d

    def forces(self,x,u):
        w,f,d=self.coupling(x,u)
        dx=x@J.T
        dx[:,1::2]+=f*w*FREQ
        return dx,.5*d*np.sum(x[:,::2]*w,axis=1,keepdims=True)

    def potential(self,x,u):
        w,f,_=self.coupling(x,u)
        return .5*(np.sum(x*x,axis=1)-f*np.sum(x[:,::2]*w,axis=1))


@lru_cache(maxsize=2)
def integrate(order):
    r,w=np.polynomial.legendre.leggauss(order)
    r=(r+1)*.5
    return r,.5*w*lobe(r)[1]


def features(x,m,tau,order=32):
    """Integral of the freely moving outer products against each spatial derivative."""
    r,w=integrate(order)
    results=[]
    for j in range(m):
        angle=((j+r)*tau/m)[:,None]*FREQ
        q=np.cos(angle)*x[:,None,::2]+np.sin(angle)*x[:,None,1::2]
        results.append(np.einsum("nki,nkj->nij",q*w[None,:,None],q))
    return np.stack(results,axis=1)


def response(x,matrices,tau):
    return .5*np.einsum("nmij,mij->n",features(x,len(matrices),tau),matrices)


def train(x,y,m,tau,order=32):
    v=x/np.linalg.norm(x,axis=1)[:,None]
    a=features(v,m,tau,order).reshape(len(v),-1)
    c=np.linalg.solve(a@a.T+.01*np.eye(len(v)),y)
    b=(c@a).reshape(m,8,8)
    b=(b+b.transpose(0,2,1))*.5
    return np.rint(b*(8192/np.linalg.norm(b)))/65536
