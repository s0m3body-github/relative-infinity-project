"""A transverse coupling with a nonzero average. Two equal guided parts."""
from dataclasses import dataclass
from functools import lru_cache

import numpy as np

from ..crossing import E0, NoCrossing
from ..spectrum import TURN, traceless
from ..temporary import FREQ
from .track import N, OMEGA, Shaped, inverse, quadrature


class Contact:
    """D acts on the transverse separation directly. There is no axial primitive."""
    def __init__(self,a):
        if a.shape!=(16,16) or not np.array_equal(a,a.T):
            raise ValueError("symmetric matrices only")
        self.coefficients=Shaped(traceless(a),1).derivatives.copy()
        self.mean=np.diag(np.diag(a).reshape(8,2).sum(axis=1))
        # A constant c contributes c to the endpoint and c to the first
        # duration derivative of every nonzero complex moment at resonance.
        for j,c in enumerate(np.diag(self.mean)):
            right=np.array([-c,0.,0.,0.,-c,0.])
            d=inverse(j+1,j+1,1)[0]@right
            self.coefficients[:,9*j]+=d
            self.coefficients[:,64+9*j]+=np.r_[OMEGA*d[N:],-OMEGA*d[:N]]

    def slope(self,u):
        t=u*OMEGA
        z=np.concatenate((np.cos(t),np.sin(t)),axis=-1)@self.coefficients
        z=z.reshape((*t.shape[:-1],2,8,8))
        return z[...,0,:,:]+self.mean,z[...,1,:,:]

    @lru_cache(maxsize=8)
    def bounds(self):
        n=2048
        d,_=self.slope(np.arange(n)[:,None]/n)
        loss=np.sum(np.linalg.norm(self.coefficients[:,64:],axis=1))/(2*n)
        return dict(gradient=float(np.max(np.linalg.norm(d,axis=(1,2)))+loss))


def residual(t,a):
    u,w=quadrature()
    d,_=t.slope(u)
    phase=TURN*u*FREQ
    f=np.zeros((len(u),8,16))
    g=np.zeros_like(f)
    j=np.arange(8)
    f[:,j,2*j]=np.cos(phase)
    f[:,j,2*j+1]=np.sin(phase)
    g[:,j,2*j]=-phase*np.sin(phase)
    g[:,j,2*j+1]=phase*np.cos(phase)
    m=np.einsum("i,ijk->jk",w,f.transpose(0,2,1)@d@f)
    p=np.einsum("i,ijk->jk",w,g.transpose(0,2,1)@d@f)
    return max(float(np.max(abs(z))) for z in [m-a,p+p.T,*t.slope(0.),*t.slope(1.)])


@dataclass
class Exit:
    p1: np.ndarray
    p2: np.ndarray
    forward: np.ndarray
    energy1: np.ndarray
    energy2: np.ndarray
    defect: np.ndarray

    @property
    def difference(self):
        return self.p1-self.p2


def direct(x,t,n,forward=1.,lateral=0.,relative=0.):
    """Time integration in both individual positions and conjugate momenta."""
    if n<1 or t.bounds()["gradient"]>=32.:
        raise ValueError("invalid contact")
    v,c,r,u=np.broadcast_arrays(forward,lateral,relative,np.zeros(len(x)))
    if np.any(v<=0.):
        raise NoCrossing("bad incoming velocity")
    # s/ell, z1/ell, z2/ell, v0*P_s, v0*p_1, v0*p_2
    state=np.column_stack((x,u,u,u,2*E0*v,E0*(c+r),E0*(c-r)))
    def rhs(y):
        if np.any(y[:,16]>1+1.e-12) or np.any(y[:,19]<=0.):
            raise NoCrossing("invalid time step")
        d,e=t.slope(y[:,16:17])
        q=y[:,:16:2]
        p=y[:,1:16:2]
        # Q, p interleave. Both parts sample the same spring field.
        h=np.tanh(16*(y[:,17:18]-y[:,18:19]))
        dq=np.einsum("nij,nj->ni",d,q)
        longitudinal=np.einsum("ni,nij,nj->n",q,e,q)[:,None]*h/64
        lateral_force=np.sum(q*dq,axis=1,keepdims=True)*(1-h*h)/4
        dx=np.empty_like(x)
        dx[:,::2]=TURN*FREQ*p
        dx[:,1::2]=TURN*FREQ*(h*dq/32-q)
        return np.hstack((dx,y[:,19:20]/(2*E0),y[:,20:22]/E0,
                          longitudinal,lateral_force,-lateral_force))

    for _ in range(4*n+100):
        gap=1-state[:,16]
        if np.all(gap<=2.e-14):
            break
        h=np.minimum(1/n,.9*2*E0*np.maximum(gap,0)/state[:,19])[:,None]
        k1=rhs(state)
        k2=rhs(state+h*k1/3)
        k3=rhs(state+h*(k2-k1/3))
        k4=rhs(state+h*(k1-k2+k3))
        state+=h*(k1+3*k2+3*k3+k4)/8
    else:
        raise NoCrossing("no exit")
    if (not np.all(np.isfinite(state)) or np.any(state[:,19]<=0.) or
            np.any(state[:,16]>1+1.e-12)):
        raise NoCrossing("invalid final state")
    f,a,b=state[:,19:].T
    e1=(f*f/4+a*a)/(2*E0)
    e2=(f*f/4+b*b)/(2*E0)
    defect=e1+e2-E0*(v*v+c*c+r*r)+.5*np.sum(state[:,:16]**2-x*x,axis=1)
    return Exit(a,b,f,e1,e2,defect)
