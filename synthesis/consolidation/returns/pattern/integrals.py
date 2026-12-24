"""Interpolate between vector and scalar classical Dirac interactions in chiral variables."""
from pathlib import Path
import numpy as np
from rip_queue.data import sha
from . import motion as m, identity as i

MIX = ["0","0.125","0.5","1"]
GAPS = ["14","21"]
PHASES = [str(n) for n in range(16)]


def archive():
    return dict(integrals=sha(Path(__file__)),motion=sha(Path(m.__file__)),identity=i.archive())


def rest(a,e):
    y,b = np.sqrt(e),np.sqrt(1-e)
    return dict(Q=float(4*(np.arctan(b*np.tan(a))/b if b else np.tan(a))),
                E=float(4*(np.arctanh(y*np.sin(a))/y if y else np.sin(a))),
                frequency=float(np.cos(a)))


def angle(q,e):
    b = np.sqrt(1-e)
    if not 0<q*b<2*np.pi and b:
        raise ValueError("outside branch")
    return float(np.arctan(np.tan(q*b/4)/b if b else q/4))


def wave(x,a,s,e):
    h = np.hypot(1.,s)
    f = np.arctan(np.tan(.5*a)*np.tanh(np.sin(a)*h*x))
    return m.profile(x,a,s,0.)/np.sqrt(1-e*np.sin(2*f)**2)


def stepper(n,e):
    if e==0.:
        return m.stepper(n,0.)
    h = .5/n
    def phase(z):
        if e==1.:
            return z
        return z*np.exp(1j*h*(1-e)*(z[::-1].real**2+z[::-1].imag**2))
    def reverse(z):
        a = h*(1.-e*(z[0].conj()*z[1]).real)
        return np.cos(a)*z-1j*np.sin(a)*z[::-1]
    def step(z):
        z = reverse(phase(z))
        z = np.stack([np.roll(z[0],1),np.roll(z[1],-1)])
        return phase(reverse(z))
    return step


def densities(z,n,e):
    # K is twice (7) of Pelinovsky & Shimabukuro after conjugating and scaling by 1/sqrt(2).
    u,v = z
    a,b = abs(z)**2
    dx = m.derivative(z,1/n)
    p,q = (z.conj()*dx).imag
    S = (u.conj()*v).real
    H = p-q+2*S-(1-e)*a*b-e*S*S
    K = np.sum(abs(dx)**2,axis=0)-.5*p*(a+2*b)+.5*q*(2*a+b)+(a+b)*(.5*a*b-S)
    return dict(Q=a+b,E=H,P=p+q,K=K)


def account(z,n,e):
    return {k:float(np.sum(v)/n) for k,v in densities(z,n,e).items()}


def envelope(x):
    # Smooth cutoff over 3 to 4 Gaussian widths. Every derivative vanishes at the ends.
    t = x/1.4
    a = np.clip(abs(t)-3.,0.,1.)
    b = np.exp(-1/np.maximum(a,1.e-12))
    c = np.exp(-1/np.maximum(1.-a,1.e-12))
    return np.exp(-.5*t*t)*c/(b+c)


def packets(x,n,sep,j):
    y = envelope(x)
    amp = np.sqrt(n/(2*np.dot(y,y)))
    f = np.sqrt(1.6)*y+np.sqrt(.4)*np.exp(1j*np.pi*j/8)*(envelope(x-sep)+envelope(x+sep))
    return amp*np.array([f,f])
