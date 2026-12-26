"""Unequal scalar masses. Integrate the second Feynman parameter analytically."""
from functools import lru_cache
from math import cosh, log, exp, pi, sinh, sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre

MASSES = (.2, .8)
METRIC = np.diag([1., -1.])


@lru_cache(None)
def panels(order, binding, leg, depth):
    # Complete the square without subtracting nearly equal mass squares at threshold.
    a,b = MASSES[leg], MASSES[1-leg]
    s = (1-binding)**2
    z0 = (s+b*b-a*a)/(2*s)
    gap = binding*(2-binding)*(s-(a-b)**2)/(4*s)
    if not (0 < z0 < 1 and gap > 0):
        raise ValueError("outside the near-threshold integration rule")
    edges = {0., 1., z0}
    width = sqrt(gap/s)
    while width < 1:
        edges.update(x for x in (z0-width, z0+width) if 0 < x < 1)
        width *= 2
    # Resolve z close to zero in the large-transfer test.
    edges.update(2.**(-j) for j in range(1, depth+1))
    edges = np.array(sorted(edges))
    nodes,weights = roots_legendre(order)
    half = np.diff(edges)[:,None]/2
    z = (edges[:-1,None]+half*(1+nodes)).ravel()
    return z,(half*weights).ravel()/(4*pi),gap+s*(z-z0)**2


@lru_cache(None)
def normalization(order, binding):
    z,w,d = panels(order,binding,0,4)
    return float(w@(1/d)), float(w@(z*(1-z)/d**2))


def integrals(q, order, binding):
    _,n = normalization(order,binding)
    for i, mass in enumerate(MASSES):
        z,w,d = panels(order,binding,i,max(4, int(np.log2(1+q))+5))
        b = (.5*q*z)**2
        a = d+b
        # The average of 1/(a-b*t^2) for -1 <= t <= 1.
        first = np.arcsinh(np.sqrt(b/d))/np.sqrt(b*a) if q else 1/d
        second = (1/d+first)/(2*a)
        # b times the average of t^2/(a-b*t^2)^2.
        weighted = .5*(1/d-first)
        yield mass,z,w*z/n,second,weighted


def numerator(q, xi=0., binding=.02, order=40):
    pi0,n = normalization(order,binding)
    return float(sum((m*m+xi*q*q/2)*(w@second)
                     for m,_,w,second,_ in integrals(q,order,binding))-pi0/n)


def zero(binding=.02, order=40):
    return brentq(lambda q: numerator(q,0.,binding,order), 1., 4., xtol=2e-14)


def crossings(order):
    def f(t):
        return numerator(exp(t),1/32,.02,order)
    return [exp(brentq(f, *interval)) for interval in ((0.,log(3.)),(log(3.),100*log(2.)))]


def reading(q, order=40):
    pi0,n = normalization(order,.02)
    contact = pi0/n
    e2 = .98**2 + q*q/4
    trace, total, positive = -contact, 0., 0.
    # Average the full shifted bilinear, keeping the component and trace tests distinct.
    pp, qq, scalar = 0., 0., 0.
    for i,(m,z,w,second,weighted) in enumerate(integrals(q,order,.02)):
        integral = w@second
        trace += m*m*integral
        total += integral
        if not i:
            charge = w@((1-z)*second)
        positive += w@((1-z)**2*second+weighted/e2)
        pp += 2*(w@((1-z)**2*second))
        qq += 2*(w@weighted)-q*q*integral/2
        scalar += w@(((1-z)**2*e2+q*q/4-m*m)*second-weighted)
    minimal = trace/e2
    half = minimal+q*q*total/(4*e2)
    err = abs(half-positive)
    frames = []
    for eta in (0.,.4,-.8):
        p = sqrt(e2)*np.array([cosh(eta),sinh(eta)])
        axis = np.array([sinh(eta),cosh(eta)])
        raw = pp*np.outer(p,p)+qq*np.outer(axis,axis)-scalar*METRIC
        current = raw-contact*METRIC
        correction = .5*q*q*total*(np.outer(axis,axis)+METRIC)
        if eta == 0:
            free = raw[1,1]
        for tensor,g in ((current,minimal),(current+correction,half)):
            err = max(err, np.max(abs(tensor-2*g*np.outer(p,p))),
                      np.max(abs(q*axis@METRIC@tensor)))
        frames.append(dict(rapidity=eta, minimal=current.tolist(), half=(current+correction).tolist()))
    return dict(Q=q, minimal=float(minimal), half=float(half), positive=float(positive),
                electric=float(charge), tensor_error=float(err), free11=float(free),
                contact11=contact, frames=frames)
