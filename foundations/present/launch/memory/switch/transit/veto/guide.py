"""A single moving guide with several equal sliding parts and one coupled mode."""
from dataclasses import dataclass
from math import comb

import numpy as np

from ...crossing import E0, NoCrossing
from ...temporary import FREQ
from ...spectrum import TURN


def weights(n):
    if n<2:
        raise ValueError("need a nonconstant mode")
    a=np.array([(-1.)**i*comb(n-1,i) for i in range(n)])
    return a*np.sqrt(n)/np.linalg.norm(a)


B=np.sqrt(1.5)*np.array([1.,0.,-1.])
G=weights(3)


def dot(a,b):
    return np.einsum("ni,ni->n",a,b)


def exit_marks(impulse):
    return np.sign(np.rint(impulse)).astype(int)


@dataclass
class Exit:
    x: np.ndarray
    forward: np.ndarray
    p: np.ndarray
    impulse: np.ndarray
    defect: np.ndarray
    lost_momentum: np.ndarray


def motion(x,t,n,forward,vel,position,g):
    """Evolve the physical components in time. Keep every individual momentum."""
    m=g.shape[1]
    if (n<1 or m<2 or g.shape!=vel.shape or vel.shape!=position.shape
            or t.bounds()["gradient"]>=32 or min(forward)<=0
            or np.max(abs(dot(g,g)-m))>1.e-10 or np.max(abs(g.sum(axis=1)))>1.e-10):
        raise ValueError("invalid mode, travel speed or stiffness")
    # Momentum unit is 1e-10 / nominal speed. Positions are in track lengths.
    mass=2*E0/m
    p0=mass*vel
    y=np.column_stack((x,np.zeros(len(x)),2*E0*forward,position,p0))

    def rhs(a):
        if np.any(a[:,16]>1+1.e-12) or np.any(a[:,17]<=0.):
            raise NoCrossing("lost the transmission branch")
        d,e=t.slope(a[:,16:17])
        s=a[:,:16:2]
        b=np.tanh(32*dot(a[:,18:18+m],g)/m)[:,None]
        ds=np.einsum("nij,nj->ni",d,s)
        dx=np.empty_like(x)
        dx[:,::2]=TURN*FREQ*a[:,1:16:2]
        dx[:,1::2]=TURN*FREQ*(b*ds/32-s)
        force=np.einsum("ni,nij,nj->n",s,e,s)[:,None]*b/64
        kick=dot(s,ds)[:,None]*(1-b*b)/2
        return np.hstack((dx,a[:,17:18]/(2*E0),force,a[:,-m:]/mass,kick*g/m))

    for _ in range(4*n+100):
        gap=1-y[:,16]
        if max(gap)<=2.e-14:
            break
        h=np.minimum(1/n,.9*2*E0*np.maximum(gap,0)/y[:,17])[:,None]
        a=rhs(y)
        b=rhs(y+h*a/3)
        c=rhs(y+h*(b-a/3))
        d=rhs(y+h*(a-b+c))
        y+=h*(a+3*b+3*c+d)/8
    else:
        raise NoCrossing("late exit")
    if not np.all(np.isfinite(y)) or np.any(y[:,16]>1+1.e-12) or np.any(y[:,17]<=0.):
        raise NoCrossing("invalid exit")
    p=y[:,-m:]
    defect=(.5*dot(y[:,:16]-x,y[:,:16]+x)+dot(p-p0,p+p0)/(2*mass)
            +(y[:,17]-2*E0*forward)*(y[:,17]+2*E0*forward)/(4*E0))
    return Exit(y[:,:16],y[:,17],p,dot(g,p),defect,(p-p0).sum(axis=1))
