"""Rotations in a qubit and in a plane. Only the comparator sign is available."""
from math import atan,cos,pi,sin,sqrt,tan
from itertools import product
import numpy as np
from ..twins.spin import I,Z,X

SIGNS = (-1,1)
START = (I+Z)/2


def angle(n,v):
    return pi/2 if n==1 else atan(tan(pi/(2*n))/v) if v else 0.


def turn(theta):
    a,b = cos(theta/2),sin(theta/2)
    return np.array([[a,-b],[b,a]])


def operator(s,strength):
    return sum(sqrt((1+t*s*strength)/2)*(I+t*X)/2 for t in SIGNS)


def instrument(x,z,s,strength):
    """Classical unit pointer with a stochastic read and outcome-dependent kick."""
    w = 1+s*strength*x
    if w<1e-14:
        return 0.,float(s),0.
    return w/2,(x+s*strength)/w,z*sqrt(1-strength**2)/w


def expected(v,c,n,phi,strength=0.,key=1.,period=1):
    """E[M X] and E[Z] for hidden M and two components of a unit pointer."""
    r,u = 0.,1.
    a,b = cos(phi),v*sin(phi)
    for i in range(1,n+1):
        r,u = a*c*r+b*u,a*u-b*c*r
        if i<n:
            r *= key
            u *= key*(sqrt(1-strength**2) if i%period==0 else 1)
    return r


def density(v,c,n,phi,strength=0.,key=1.,period=1):
    """Two subnormalized spin states. No conditioning on the true mask in a gate."""
    state = {m: START/2 for m in SIGNS}
    gates = {s:turn(phi*s) for s in SIGNS}
    weak = [operator(b,strength) for b in SIGNS]
    for i in range(1,n+1):
        new = {}
        for m in SIGNS:
            before = sum((1+c*m*h)*state[h]/2 for h in SIGNS)
            rho = sum((1+m*s*v)*(g@before@g.T)/2 for s,g in gates.items())
            if i<n:
                if i%period==0:
                    rho = sum(k@rho@k.T for k in weak)
                rho = key*rho+(1-key)*I*np.trace(rho)/2
            new[m] = rho
        state = new
    return float(np.trace(X@(state[1]-state[-1])))


def rotor(v,c,n,size,step):
    """A finite wheel with sign-controlled integer jumps and a sinusoidal lamp."""
    state = np.zeros((2,size))
    state[:,0] = .5
    for _ in range(n):
        tmp = (1+c)*state/2+(1-c)*state[::-1]/2
        for j,m in enumerate(SIGNS):
            state[j] = sum((1+m*s*v)*np.roll(tmp[j],s*step)/2 for s in SIGNS)
    return float((state[1]-state[0])@np.sin(2*pi*np.arange(size)/size))


def path(v,c,n,phi,strength):
    """Compare every joint record of noisy intermediate reads and the last read.

    The path probability sums over hidden masks independently of the observer.
    Each instrument is conditioned on its own actual outcome.
    """
    worst = mass = 0.
    rows = 0
    gate = {s:turn(s*phi) for s in SIGNS}
    weak = {s:operator(s,strength) for s in SIGNS}
    for hints in product(SIGNS,repeat=n):
        law = {s:.5 for s in SIGNS}
        for z in hints:
            law = {m:sum(law[h]*(1+h*m*c)/2 for h in SIGNS)*(1+m*z*v)/2 for m in SIGNS}
        for results in product(SIGNS,repeat=n-1):
            rho = START
            x,u,p = 0.,1.,1.
            for i,z in enumerate(hints):
                g = gate[z]
                rho = g@rho@g.T
                x,u = x*cos(phi)+u*z*sin(phi),u*cos(phi)-x*z*sin(phi)
                if i<n-1:
                    b = results[i]
                    rho = weak[b]@rho@weak[b].T
                    w,x,u = instrument(x,u,b,strength)
                    p *= w
            for b in SIGNS:
                physical = float(np.trace((I+b*X)@rho)/2)
                pointer = p*(1+b*x)/2
                mass += physical*sum(law.values())
                worst = max(worst,abs(physical-pointer))
                rows += 1
    return dict(records=rows,error=max(worst,abs(1-mass)))
