"""A transverse canonical pointer. Positions use track lengths, time uses 8 pi."""
from dataclasses import dataclass

import numpy as np

from ..balance import classify
from ..crossing import E0, J, NoCrossing
from ..spectrum import TURN
from ..temporary import FREQ


@dataclass
class Reading:
    kick: np.ndarray
    forward: np.ndarray
    drift: np.ndarray
    defect: np.ndarray
    minimum: np.ndarray
    state: np.ndarray


def observe(kick):
    """The sign after one rounding of outgoing p_z times nominal speed."""
    return classify(np.rint(kick))


def transit(x,t,n,rate=1.,tilt=0.,offset=0.,energy=E0,timed=False):
    """Canonical momentum times nominal speed has units of energy.

    Change the incident speed at fixed mass with rate. The reserve control
    changes mass at fixed nominal speed, never the kick meter's calibration.
    """
    if n<1 or energy<=0 or np.any(np.asarray(rate)<=0):
        raise ValueError("invalid crossing")
    rates,tilts,offsets,_=np.broadcast_arrays(rate,tilt,offset,np.zeros(len(x)))
    f0=2*energy*rates*np.cos(tilts)
    z0=2*energy*rates*np.sin(tilts)
    field=np.column_stack((x,offsets,f0,z0,np.zeros(len(x))))
    minimum=f0.copy()
    if t.bounds()["gradient"]>=32.:
        raise ValueError("unverified transverse stiffness")

    def rhs(s,y):
        # Last variable is elapsed time / TURN along the track, or u in time.
        v=y[:,17:18]/(2*energy)
        np.minimum(minimum,y[:,17],out=minimum)
        if np.any(v<=0.):
            raise NoCrossing("lost forward branch")
        u=y[:,19:20] if timed else s
        if timed and np.any(u>1+1.e-12):
            raise NoCrossing("missed exit")
        d,e=t.slope(u)
        q=y[:,:16:2]
        dq=q@d if d.ndim==2 else np.einsum("ni,nij->nj",q,d)
        eq=q@e if e.ndim==2 else np.einsum("ni,nij->nj",q,e)
        b=np.tanh(32*y[:,16:17])
        h=b/32
        dx=y[:,:16]@J.T
        dx[:,1::2]+=dq*h*FREQ
        forward=.5*h*np.sum(q*eq,axis=1,keepdims=True)
        side=.5*(1-b*b)*np.sum(q*dq,axis=1,keepdims=True)
        z=np.hstack((TURN*dx,y[:,18:19]/(2*energy),forward,side,v if timed else np.ones_like(v)))
        return z if timed else z/v

    h=1/n
    if timed:
        # RK 3/8 in physical time with per-carrier final steps.
        for _ in range(4*n+100):
            gap=1-field[:,19]
            if np.all(gap<=2.e-14):
                break
            step=np.minimum(h,.9*2*energy*np.maximum(gap,0)/field[:,17])[:,None]
            a=rhs(None,field)
            b=rhs(None,field+step*a/3)
            c=rhs(None,field+step*(b-a/3))
            d=rhs(None,field+step*(a-b+c))
            field+=step*(a+3*b+3*c+d)/8
            if np.any(field[:,19]>1+1.e-12):
                raise NoCrossing("late stop")
        else:
            raise NoCrossing("no exit in time")
    else:
        for i in range(n):
            u=i*h
            a=rhs(u,field)
            b=rhs(u+h/2,field+h*a/2)
            c=rhs(u+h/2,field+h*b/2)
            d=rhs(u+h,field+h*c)
            field+=h*(a+2*b+2*c+d)/6
    f,z=field[:,17],field[:,18]
    np.minimum(minimum,f,out=minimum)
    if np.any(minimum<=0.) or not np.all(np.isfinite(field)):
        raise NoCrossing("invalid exit")
    defect=.5*np.sum(field[:,:16]**2-x*x,axis=1)+((f-f0)*(f+f0)+(z-z0)*(z+z0))/(4*energy)
    return Reading(z,f,field[:,16],defect,minimum,field[:,:16])
