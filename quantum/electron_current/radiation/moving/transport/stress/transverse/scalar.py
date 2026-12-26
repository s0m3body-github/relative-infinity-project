"""Continuum contact bubble in 2+1 dimensions, with independent longitudinal stress."""
from functools import lru_cache
from math import atan, atanh, pi, sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre, j0

MASSES = (.2, .8)
M = .98
S = M*M
WIDTH = 24.


def bubble(s):
    """Common factor 1/(8 pi) removed. The two masses sum to one."""
    if s == 0:
        return 2.
    v = sqrt(abs(s))
    return 2*(atanh(v) if s > 0 else atan(v))/v


L = bubble(S)
N = (1/(1-S)-L/2)/S


def spectrum(rho):
    """Covariant kinetic subtraction. Verify the extra branch on the negative axis."""
    def propagator(s):
        return bubble(s)-L-rho*N*(s-S)

    extra = other = None
    if rho:
        if not 0 < rho < (L-2)/(S*N):
            raise ValueError("outside the two-pole control")
        extra = brentq(propagator, -L/(rho*N), 0.)
        other = (1/(1-extra)-bubble(extra)/2)/extra-rho*N
    return dict(rho=rho, slope=(1-rho)*N, at_zero=propagator(0.), extra=extra,
                other_slope=other, residual=propagator(extra if extra is not None else S))


@lru_cache(None)
def panels(order):
    x, w = roots_legendre(order)
    edges = np.array([0., .1, .2, .3, .5, .7, .8, .9, 1.])
    half = np.diff(edges)[:, None]/2
    z = (edges[:-1, None]+half*(1+x)).ravel()
    weight = (half*w).ravel()
    return z, weight, [z*a*a+(1-z)*b*b-S*z*(1-z)
                       for a, b in (MASSES, MASSES[::-1])]


def reduced(q, order, rho=0.):
    """Carry out the inner integral analytically. t=z*v, 0<=v<=1 by symmetry."""
    z, w, legs = panels(order)
    A = D = 0.
    moments = []
    for gap in legs:
        y = (.5*q*z)**2/gap
        measure = .5*w*z/(N*gap**1.5)
        i0 = measure/(1+y)
        # Average v²/(1+y(1-v²))^(3/2), avoiding cancellation at small y.
        small = y < 1e-4
        factor = np.empty_like(y)
        r = y[small]
        factor[small] = 1/3-r/5+r*r/7-r**3/9+r**4/11
        v = np.sqrt(y[~small])
        factor[~small] = (1-np.arctan(v)/v)/v**2
        A += float(i0@((1-z)**2))
        D += float(measure@(z*z*factor)-i0.sum())
        moments.append(float(i0.sum()))
    norm = 1-rho
    return dict(A=(A-rho)/norm, minimal=(D+rho)/norm, half=(D+sum(moments)+rho)/norm,
                first=(D+moments[0]+rho)/norm, second=(D+moments[1]+rho)/norm)


def tensor(q, order):
    """Unreduced shifted vertex. Integrate both parameters and add the contact last."""
    z, w, legs = panels(order)
    x, wt = roots_legendre(2*order)
    v = (1-x)/2
    t = z[:, None]*(1-v**4)
    measure = (z*w)[:, None]*(2*wt*v**3)/2/N
    y, e2 = q*q, S+q*q/4
    c = (1-z[:, None])**2*e2
    b = y*(t*t-1)/4
    time = xx = yy = shift = 0.
    for a, gap in zip(MASSES, legs, strict=True):
        den = gap[:, None]+y*(z[:, None]**2-t*t)/4
        weight = measure/den**1.5
        # The isotropic loop term survives in three spacetime dimensions.
        time += float((weight*(c+b+a*a+den)).sum())
        xx += float((weight*(c+b-a*a-den)).sum())
        yy += float((weight*(c-b-a*a-den)).sum())
        shift += float(weight.sum())*y/2
    contact = L/N
    out = dict(bare_xx=xx, xx=xx+contact, yy=yy+contact, time=time-contact,
               shift=shift, A=(time+yy)/(2*e2))
    ref = reduced(q, order)
    out["mismatch"] = max(abs(out["xx"]), abs(out["A"]-ref["A"]),
                          abs(out["yy"]+y*ref["minimal"]/2),
                          abs(out["yy"]-shift+y*ref["half"]/2),
                          abs(out["time"]-2*e2*ref["A"]-y*ref["minimal"]/2))
    return out


def pressure(law, rho, order):
    """Two-dimensional Fourier transform, then integrate the resolved radial profile."""
    nodes, w = roots_legendre(order)
    q = 6*(1+nodes)/WIDTH
    weight = w*6/WIDTH*q*np.exp(-.5*(q*WIDTH)**2)/(2*pi)
    d = np.array([reduced(k, order//4, rho)[law] for k in q])
    e = np.sqrt(S+q*q/4)
    p = -q*q*d/(8*e)
    missing = p-L/N/(1-rho)/(2*e)
    disks = []
    for size in (6, 12):
        half = size*WIDTH/2
        r = (nodes+1)*half
        kernel = j0(np.outer(r, q))
        values = kernel@(weight*p)
        area = 2*pi*r*w*half
        disks.append(dict(widths=size, integral=float(area@values),
                          moment=float(2*M*((area*r*r)@values)),
                          low=float(values.min()), high=float(values.max()),
                          omitted=float(area@(kernel@(weight*missing)))))
    return dict(law=law, rho=rho, disks=disks, omitted=disks[-1]["omitted"],
                D=reduced(0., order//4, rho)[law])
