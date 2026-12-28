"""Hamiltonian track with reciprocal forces. Work units are 1e-10, x and s units 1e-5."""
from dataclasses import dataclass

import numpy as np

E0=1.e5
J=np.kron(np.diag(np.arange(1,9)/4),np.array([[0.,1.],[-1.,0.]]))


class NoCrossing(Exception):
    """The forward branch ceased to be available. Never infer a transmitted bit."""


@dataclass(frozen=True)
class Track:
    kind: str
    matrix: np.ndarray

    def __post_init__(self):
        a=self.matrix
        if (self.kind not in ("cubic","quintic","loop") or a.shape!=(16,16)
                or not np.array_equal(a,a.T) or not np.linalg.norm(a)<1):
            raise ValueError("unapproved interaction")

    def profile(self,u):
        if self.kind=="cubic":
            return u*u*(3-2*u),6*u*(1-u)
        if self.kind=="quintic":
            return u**3*(10+u*(6*u-15)),30*(u*(1-u))**2
        return 16*(u*(1-u))**2,32*u*(1-u)*(1-2*u)

    def forces(self,x,u):
        g,d=self.profile(u)
        a=x@self.matrix
        return (x-g*a)@J.T,.5*d*np.sum(x*a,axis=1,keepdims=True)

    def potential(self,x,u):
        return .5*np.sum(x*(x-self.profile(u)[0]*(x@self.matrix)),axis=1)


@dataclass
class Exit:
    state: np.ndarray
    work: np.ndarray
    time: np.ndarray
    defect: np.ndarray
    minimum: np.ndarray


def _finish(x0,x,t,work,time,minimum):
    defect=t.potential(x,1.)-t.potential(x0,0.)+work
    if not np.all(np.isfinite(defect)) or not np.all(minimum>0):
        raise NoCrossing("lost forward motion")
    return Exit(x,work,time,defect,minimum)


def along(x0,t,tau,n,energy=E0):
    """RK4 in actuator position. Integrate the force and the elapsed time."""
    if tau<=0 or n<1 or energy<=0:
        raise ValueError("empty transit")
    h=1/n
    y=np.column_stack((x0,np.zeros((len(x0),2))))
    minimum=np.full(len(y),float(energy))
    def rhs(u,z):
        e=energy+z[:,16:17]
        if np.any(e<=0):
            raise NoCrossing("turning point")
        np.minimum(minimum,e[:,0],out=minimum)
        speed=tau*np.sqrt(energy/e)
        dx,dw=t.forces(z[:,:16],u)
        return np.hstack((speed*dx,dw,speed))
    for i in range(n):
        u=i*h
        a=rhs(u,y)
        b=rhs(u+h/2,y+a*(h/2))
        c=rhs(u+h/2,y+b*(h/2))
        d=rhs(u+h,y+c*h)
        y+=h/6*(a+2*(b+c)+d)
    np.minimum(minimum,energy+y[:,16],out=minimum)
    return _finish(x0,y[:,:16],t,y[:,16],y[:,17],minimum)


def timed(x0,t,tau,n,energy=E0,mass=None,length=None,react=True):
    """Independent time integration with canonical actuator position and momentum."""
    length=np.sqrt(2*E0) if length is None else length
    mass=2*energy*(tau/length)**2 if mass is None else mass
    if min(tau,energy,mass,length,n)<=0:
        raise ValueError("empty transit")
    initial=np.sqrt(2*mass*energy)
    y=np.column_stack((x0,np.zeros(len(x0)),np.full(len(x0),initial)))
    clock=np.zeros(len(y))
    minimum=np.full(len(y),float(energy))
    def rates(z):
        u=z[:,16:17]/length
        p=z[:,17:18]
        if np.any(p<=0) or np.any(u>1+1e-12):
            raise NoCrossing("turn or missed boundary")
        dx,f=t.forces(z[:,:16],u)
        return np.hstack((dx,p/mass,f*(float(react)/length)))
    for _ in range(4*n+100):
        gap=length-y[:,16]
        if np.all(gap<=2e-14*length):
            break
        h=np.minimum(tau/n,.9*mass*np.maximum(gap,0)/y[:,17])[:,None]
        # Third-order stages and a weighted fourth-order output (3/8 rule).
        k1=rates(y)
        k2=rates(y+h*k1/3)
        k3=rates(y+h*(k2-k1/3))
        k4=rates(y+h*(k1-k2+k3))
        y+=h/8*(k1+3*k2+3*k3+k4)
        clock+=h[:,0]
        if np.any(y[:,17]<=0) or np.any(y[:,16]>length*(1+1e-12)):
            raise NoCrossing("did not traverse in forward direction")
        np.minimum(minimum,y[:,17]**2/(2*mass),out=minimum)
    else:
        raise NoCrossing("lost crossing")
    return _finish(x0,y[:,:16],t,y[:,17]**2/(2*mass)-energy,clock,minimum)


def project(exit_state):
    """Only the physical kinetic change relative to the calibrated incoming energy."""
    return np.rint(exit_state.work).astype(np.int64)


def interpret(change):
    return np.where(change==0,-1,(change<0).astype(int))
