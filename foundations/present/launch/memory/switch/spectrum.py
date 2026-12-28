"""Synthesize a trace-free work form from a stationary path of position springs."""
import numpy as np

from .crossing import J
from .temporary import FREQ

TURN=8*np.pi


def traceless(a):
    b=np.array(a,dtype=float)
    j=np.arange(0,16,2)
    d=(b[...,j,j]+b[...,j+1,j+1])/2
    b[...,j,j]-=d
    b[...,j+1,j+1]-=d
    return b


def design(x,y):
    v=x/np.linalg.norm(x,axis=1)[:,None]
    f=traceless(v[:,:,None]*v[:,None,:]).reshape(len(v),-1)
    c=np.linalg.solve(f@f.T+.01*np.eye(len(v)),y)
    a=(c@f).reshape(16,16)
    a=.5*(a+a.T)
    return traceless(np.rint(a*(1024/np.linalg.norm(a)))/2048)


class Profile:
    def __init__(self,a,back=False):
        if (a.shape!=(16,16) or not np.array_equal(a,a.T) or
                np.max(abs(a-traceless(a)))>1e-14):
            raise ValueError("unreachable first variation")
        c=np.zeros((17,8,8))
        s=np.zeros_like(c)
        for j in range(8):
            for k in range(j,8):
                (qq,qp),(pq,pp)=a[2*j:2*j+2,2*k:2*k+2]
                if j!=k:
                    c[k-j-1,j,k]=c[k-j-1,k,j]=qq+pp
                    s[k-j-1,j,k]=s[k-j-1,k,j]=qp-pq
                c[j+k+1,j,k]=c[j+k+1,k,j]=qq-pp
                s[j+k+1,j,k]=s[j+k+1,k,j]=qp+pq
        # A seventeenth harmonic makes the endpoint derivative vanish.
        c[-1]=-np.sum(c[:-1],axis=0)
        if back:
            c=-c
        self.freq=2*np.pi*np.arange(1,18)
        scale=2/self.freq[:,None,None]
        self.limit=float(np.linalg.norm(np.sum(scale*(abs(c)+2*abs(s)),axis=0)))
        if not self.limit<1:
            raise ValueError("positive stiffness not established")
        self.offset=np.sum(scale*s,axis=0)
        values=np.concatenate((-scale*s,scale*c),axis=0)
        deriv=np.concatenate((2*c,2*s),axis=0)
        self.coefficients=np.stack((values,deriv),axis=1).reshape(34,128)

    def profile(self,u):
        theta=u*self.freq
        a=np.concatenate((np.cos(theta),np.sin(theta)),axis=-1)@self.coefficients
        a=a.reshape((*theta.shape[:-1],2,8,8))
        return self.offset+a[...,0,:,:],a[...,1,:,:]

    def forces(self,x,u):
        b,d=self.profile(u)
        q=x[:,::2]
        dx=x@J.T
        dx[:,1::2]+=(q@b if b.ndim==2 else np.einsum("ni,nij->nj",q,b))*FREQ
        y=q@d if d.ndim==2 else np.einsum("ni,nij->nj",q,d)
        return dx,.5*np.sum(q*y,axis=1,keepdims=True)

    def potential(self,x,u):
        b,_=self.profile(u)
        q=x[:,::2]
        return .5*(np.sum(x*x,axis=1)-np.sum(q*(q@b),axis=1))


def recover(path):
    """Periodic quadrature exact through frequency 33 before floating-point error."""
    u=np.arange(64)[:,None]/64
    a=u*TURN*FREQ
    q=np.zeros((64,8,16))
    j=np.arange(8)
    q[:,j,2*j]=np.cos(a)
    q[:,j,2*j+1]=np.sin(a)
    return np.mean(q.transpose(0,2,1)@path.profile(u)[1]@q,axis=0)
