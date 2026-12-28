"""Build a static spring profile by interpolating selected Fourier moments."""
from functools import lru_cache

import numpy as np

from ..releases import inputs
from ..spectrum import Profile, design, traceless

N=24
H=np.arange(1,N+1)
OMEGA=2*np.pi*H


def target():
    _,x,_=inputs("training")
    return .25*design(np.rint(x),np.tile([1.,-1.],len(x)//2))


def moment(n,power):
    """Integral of u**power * exp(2 pi i n u) on the unit interval at integer n."""
    i=np.zeros(n.shape,complex)
    i[n==0]=1/(power+1)
    if power:
        k=n!=0
        i[k]=(1-power*moment(n[k],power-1))/(2j*np.pi*n[k])
    return i


@lru_cache(maxsize=108)
def inverse(j,k,order):
    """D is a sum of cosines followed by sines. Rows enforce contact and moments."""
    rows=[np.r_[np.ones(N),np.zeros(N)],np.r_[np.zeros(N),OMEGA]]
    for n in ((k-j,k+j) if j!=k else (k+j,)):
        for p in range(order+1):
            plus,minus=moment(n+H,p),moment(n-H,p)
            r=(2j*np.pi*n)**p*np.r_[(plus+minus)/2,(plus-minus)/(2j)]
            rows.extend([r.real,r.imag])
    w=np.tile(np.sqrt(1+(H/12)**2),2)
    a=np.stack(rows)/w
    scale=np.linalg.norm(a,axis=1)
    a/=scale[:,None]
    u,s,vt=np.linalg.svd(a,full_matrices=False)
    if s[-1]<1.e-10:
        raise ArithmeticError("moment map lost rank")
    return ((vt.T/s)@u.T)/w[:,None]/scale,float(s[0]/s[-1])


class Shaped(Profile):
    """Same local forces as Profile. The Fourier coefficients are fixed at assembly."""
    def __init__(self,a,order):
        if (order not in (0,1,2) or a.shape!=(16,16) or not np.array_equal(a,a.T)
                or np.max(abs(a-traceless(a)))>1.e-14):
            raise ValueError("unavailable target or derivative")
        self.order=order
        self.condition=0.
        d=np.zeros((2*N,8,8))
        for j in range(8):
            for k in range(j,8):
                transform,condition=inverse(j+1,k+1,order)
                self.condition=max(condition,self.condition)
                (qq,qp),(pq,pp)=a[2*j:2*j+2,2*k:2*k+2]
                rhs=[0.,0.]
                if j!=k:
                    rhs.extend([qq+pp,qp-pq]+[0.,0.]*order)
                rhs.extend([qq-pp,qp+pq]+[0.,0.]*order)
                d[:,j,k]=d[:,k,j]=transform@rhs
        c,s=d[:N],d[N:]
        self.freq=OMEGA
        scale=OMEGA[:,None,None]
        self.offset=np.sum(s/scale,axis=0)
        b=np.concatenate((-s/scale,c/scale))
        slope=np.concatenate((s*scale,-c*scale))
        self.coefficients=np.stack((b,d),axis=1).reshape(2*N,128)
        self.derivatives=np.stack((d,slope),axis=1).reshape(2*N,128)

    def slope(self,u):
        theta=u*self.freq
        a=np.concatenate((np.cos(theta),np.sin(theta)),axis=-1)@self.derivatives
        a=a.reshape((*theta.shape[:-1],2,8,8))
        return a[...,0,:,:],a[...,1,:,:]

    @lru_cache(maxsize=8)
    def bounds(self):
        # Distance to nearest grid point is at most 1/(2m). Bound the derivative
        # of every matrix by the sum of the Frobenius norms of its coefficients.
        m=2048
        u=np.arange(m)[:,None]/m
        b,d=self.profile(u)
        _,e=self.slope(u)
        high=self.derivatives[:,64:]
        f=np.tile(OMEGA,2)[:,None]*high
        def bound(z,dz):
            return float(np.max(np.linalg.norm(z,axis=(1,2)))+
                         np.sum(np.linalg.norm(dz,axis=1))/(2*m))
        return dict(stiffness=bound(b,self.derivatives[:,:64]),
                    gradient=bound(d,high),curvature=bound(e,f),condition=self.condition)


@lru_cache(maxsize=1)
def quadrature():
    q,w=np.polynomial.legendre.leggauss(160)
    return (q[:,None]+1)/2,w/2


def free(t,rate=1.,order=0):
    """Integral in physical coordinates. Independent of the integer moment solver."""
    u,w=quadrature()
    d=t.profile(u)[1]
    phase=u*(2*np.pi*np.arange(1,9)/rate)
    j=np.arange(8)
    def basis(p):
        f=np.zeros((len(u),8,16))
        f[:,j,2*j]=np.cos(phase+p*np.pi/2)*phase**p
        f[:,j,2*j+1]=np.sin(phase+p*np.pi/2)*phase**p
        return f
    def integrate(p,q):
        return np.einsum("i,ijk->jk",w,basis(p).transpose(0,2,1)@d@basis(q))
    ans=[integrate(0,0)]
    if order>=1:
        ans.append(integrate(1,0)+integrate(0,1))
    if order>=2:
        ans.append(integrate(2,0)+2*integrate(1,1)+integrate(0,2))
    return ans


def check(t,a,order=None):
    f,*derivatives=free(t,order=t.order if order is None else order)
    ends=[z for u in (0.,1.) for z in (*t.profile(u),t.slope(u)[1])]
    return max(float(np.max(abs(z))) for z in [f-a,*derivatives,*ends])
