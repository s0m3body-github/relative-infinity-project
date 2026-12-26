"""Differentiate the flat pole in a static source. No finite-field spectral code."""
from functools import lru_cache
from math import exp, pi, sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre

from .rule import PAIR


@lru_cache(None)
def cutoff(order=64):
    x,w = roots_legendre(order)
    t = (1+x)*pi/2
    s2 = np.sin(t/2)**2
    v = np.cos(t/2)*(1+s2/2+3*s2**2/8)
    # Write 1-v = (1-v^2)/(1+v) before the cubic subtraction.
    dv = s2**3*(40+15*s2+9*s2**2)/(64*(1+v))
    shift = -PAIR.neutral*s2**3
    return float((pi/2*(w@((dv+shift*(2+shift))/PAIR.symbol(t)**3))
                  -.5/PAIR.symbol(pi)**2)/(4*pi))


@lru_cache(None)
def panel(h, order):
    # Uniform small panels around both active momenta. Double the tail width.
    edges = [i/16 for i in range(65)]
    while edges[-1]*2 < pi/h:
        edges.append(edges[-1]*2)
    edges.append(pi/h)
    nodes,weights = roots_legendre(order)
    edges = np.array([-x for x in edges[:0:-1]]+edges)
    half = np.diff(edges)[:,None]/2
    return (edges[:-1,None]+half*(1+nodes)).ravel(), (half*weights).ravel()/(2*pi)


class Zone:
    def __init__(self,h,order=28):
        self.h = h
        self.k,self.w = panel(h,order)
        self.filters = PAIR.filter(h*self.k)**2
        a,b = [self.leg(j,self.k) for j in (0,1)]
        self.free = self.filters*(a+b)/(2*a*b)
        self.edge = (a+b)**2
        self.lam = 1/float(self.w@(self.free/(self.edge-PAIR.rest**2)))

    def leg(self,j,k,scale=1.):
        return np.hypot(scale*PAIR.masses[j],PAIR.symbol(self.h*k)/self.h)

    def hop(self,p):
        return PAIR.hop*(2*self.h*np.sin(self.h*p/2))**2

    def pole(self,p,lam=None,scale=1.):
        strength = self.lam if lam is None else lam
        a,b = self.leg(0,p-self.k,scale), self.leg(1,self.k,scale)
        d2 = (a+b)**2
        weight = self.w*self.filters*(a+b)/(2*a*b)
        target = 1/(strength*(1-strength*self.hop(p)))
        return brentq(lambda s: float(weight@(1/(d2-s)))-target,
                      0.,float(d2.min())-1e-10,xtol=5e-16,rtol=1e-15)

    def probe(self,q):
        p = q/2
        s = self.pole(p)
        insertions = []
        for j in (0,1):
            a,c = [self.leg(j,sign*p-self.k) for sign in (-1,1)]
            b = self.leg(1-j,self.k)
            left,right = (a+b)**2-s,(c+b)**2-s
            if j == 0:
                g = self.filters
                n = self.w@(g*(a+b)/(2*a*b*left**2))
            else:
                g = PAIR.filter(self.h*(p-self.k))*PAIR.filter(self.h*(p+self.k))
            # Symmetrized divided difference. Finite even at a=c.
            top = (left+right)/(a*c)+(1/a+1/c+2/b)*(a+c+2*b)
            insertions.append(float(self.w@(g*top/(4*(a+c)*left*right))))
        x = self.lam*self.hop(p)
        contact = (1-2*x)/(self.lam*(1-x)**2)
        mass = sum(m*m*u for m,u in zip(PAIR.masses,insertions,strict=True))
        base = (mass-contact)/(n*s)
        return dict(bare=float(base),matched=float(base+cutoff()*self.h**2/(n*s)),
                    frozen=float(mass/(n*s)),half=float(base+q*q*sum(insertions)/(4*n*s)),
                    pole_E2=s,norm=float(n),rest_inverse_coupling=1/self.lam)

    def bound(self):
        return -float(np.log(self.lam*(self.w@(self.free/self.edge))))/5

    def root(self,kind):
        return brentq(lambda q: self.probe(q)[kind],2.55,2.65,xtol=1e-14)


def derivative(f, step):
    return (8*(f(step)-f(-step))-(f(2*step)-f(-2*step)))/(12*step)


def uniform(h,p,step=.0005):
    grid = Zone(h)
    def one(lam):
        e = sqrt(grid.pole(p,lam))
        source = derivative(lambda s: sqrt(grid.pole(p,lam*exp(2*s),exp(s))),step)
        momentum = derivative(lambda u: sqrt(grid.pole(p*exp(u),lam)),step)
        pitch = derivative(lambda u: sqrt(Zone(h*exp(u)).pole(p,lam)),step)
        return dict(lam=lam,E=e,source=source,scale=e-momentum+pitch,pitch=pitch)
    low,high = [one(grid.lam*k) for k in (.99,1.01)]
    center = one(grid.lam)
    def slope(key):
        return (high[key]-low[key])/(high["E"]-low["E"])
    return dict(p=p,h=h,states=[low,center,high],clock=slope("source"),prediction=slope("scale"),
                clock_error=abs(slope("source")-slope("scale")),
                pole_error=max(abs(z["source"]-z["scale"]) for z in (low,center,high)))
