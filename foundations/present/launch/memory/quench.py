"""A local kinetic store crossing a step in the oscillator Hamiltonian."""
from math import sqrt

import numpy as np

from .orbit import encode

INITIAL=1.e-5
MODES=("blocks","position","energy","full")


def fit(x,y,family):
    v=x/np.linalg.norm(x,axis=1)[:,None]
    basis=v[:,:,None]*v[:,None,:]
    if family in ("blocks","position"):
        basis[:,1::2,::2]=basis[:,::2,1::2]=0
        if family=="position":
            basis[:,1::2,1::2]=0
    elif family=="energy":
        strength=(v[:,::2]**2+v[:,1::2]**2)/2
        basis=np.array([np.diag(np.repeat(r,2)) for r in strength])
    elif family!="full":
        raise ValueError(family)
    a=basis.reshape(len(x),-1)
    c=np.linalg.solve(a@a.T+.01*np.eye(len(x)),y)
    w=(c@a).reshape(16,16)
    return np.rint(1024*w/np.linalg.norm(w)).astype(np.int64)


def mechanism(w):
    if (w.shape!=(16,16) or not np.array_equal(w,w.T) or
            w.dtype!=np.int64 or np.max(np.abs(w))>1032 or np.sum(w*w)>1032**2):
        raise ValueError("unapproved quench")
    k=np.eye(16)-w/2048
    e,u=np.linalg.eigh(k)
    if e.min()<=0:
        raise ValueError("unstable")
    a=(u*np.sqrt(e))@u.T
    j=np.kron(np.diag(np.arange(1,9)/4),np.array([[0,1],[-1,0]]))
    omega,m=np.linalg.eigh(1j*a@j@a)
    evolution=np.linalg.solve(a,(m*np.exp(-4096j*omega))@m.conj().T@a)
    if np.max(abs(evolution.imag))>1.e-8:
        raise ArithmeticError("non-real propagation")
    return k,j,evolution.real


def fire(x,device):
    """Obj. The switch has its own mass-one incoming kinetic store."""
    k,j,evolution=device
    before=.5*x@x
    after=.5*x@k@x
    outside=INITIAL+before-after
    if outside<=0:
        raise ValueError("switch reflected")
    p=sqrt(2*outside)
    held=evolution@x
    defect=abs(.5*held@k@held+.5*p*p-before-INITIAL)
    return dict(energy=.5*p*p,defect=float(defect),
                change=float(np.linalg.norm(j@(k@x-x))))


def read(energy):
    """Obs and Infer. Only the outgoing kinetic reading is used."""
    y=round((energy-INITIAL)*1e10)
    return 0 if y>0 else 1 if y<0 else -1


def robust(x,w):
    """Sufficient sign bound in 1e-7 coordinates, allowing 51 integer units of error."""
    a=encode(x)
    if np.max(np.abs(a))>200000:
        raise ValueError("integer budget")
    u=w@a
    numerator=int(a@u)
    error=102*int(np.sum(abs(u)))+51**2*int(np.sum(abs(w)))+4096*5000
    return 0 if numerator>error else 1 if numerator< -error else -1
