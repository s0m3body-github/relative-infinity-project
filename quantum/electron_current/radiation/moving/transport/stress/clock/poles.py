"""Pole and response calculations using two different integration coordinates."""
from functools import lru_cache
from math import pi, sqrt
import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre

from ..rule import PAIR

A, B = PAIR.masses
M0 = PAIR.rest
ETAS = (.01, .001, .0001)


@lru_cache(None)
def nodes(n):
    z, w = roots_legendre(n)
    return (1+z)/2, w/(8*pi)


def loop(s, a=A, b=B, order=256):
    z, w = nodes(order)
    d = a*a*z+b*b*(1-z)-s*z*(1-z)
    if d.min() <= 0:
        raise ValueError("outside positive subthreshold branch")
    return float(w@(1/d)), float(w@(z*(1-z)/d**2))


@lru_cache(None)
def base():
    return 1/loop(M0*M0)[0]


def root(strength, a=A, b=B):
    return brentq(lambda s: loop(s, a, b)[0]-1/strength, -4., (a+b)**2-1e-10,
                  xtol=2e-15, rtol=1e-15)


def spatial(p, a=A, b=B, order=320):
    """Both signs of the spectator momentum, continuous time and infinite volume."""
    t, w = nodes(order)
    k = np.tan(pi*(t-.5))
    u, v = np.hypot(p-k, a), np.hypot(k, b)
    return (u+v)**2, w*pi*(1+k*k)*(1/u+1/v)


def energy2(lam, grid, start):
    kinetic, weight = grid
    s = np.asarray(start)
    for _ in range(16):
        d = kinetic-s[..., None]
        if (d <= 0).any():
            raise ValueError("pole merged with continuum")
        value = weight/d
        correction = (np.sum(value, axis=-1)-1/lam)/np.sum(value/d, axis=-1)
        s = s-correction
        if np.max(np.abs(correction)) < 2e-15:
            return s
    raise ArithmeticError("unresolved moving pole")


def stationary(eta):
    strengths = [base()*(1+j*eta) for j in (1, -1)]
    s = [root(v) for v in strengths]
    masses = list(map(sqrt, s))
    norms = [loop(x)[1] for x in s]
    grid = spatial(0.)
    direct = [float(energy2(lam, grid, M0**2)) for lam in strengths]
    waves = np.array([np.sqrt(grid[1])/(grid[0]-x) for x in direct])
    waves /= np.linalg.norm(waves, axis=1)[:, None]
    overlap = float(waves[0]@waves[1])
    # Compute the overlap integral in parameter space without a small divided difference.
    z, w = nodes(256)
    den = [z*A*A+(1-z)*B*B-x*z*(1-z) for x in s]
    visibility = float(w@(z*(1-z)/(den[0]*den[1])))/sqrt(norms[0]*norms[1])
    gap = masses[1]-masses[0]
    gradients = [-j*base()/(2*m*n*lam**2)
                 for j, m, n, lam in zip((1, -1), masses, norms, strengths)]
    err = max(abs(sqrt(q)-m) for q, m in zip(direct, masses))
    return dict(masses=masses, strength=base(), gap=gap, visibility=visibility,
                period=2*pi/gap if eta else None, minimum=(1-visibility)/2, dM=gradients,
                spatial_error=err, overlap_error=abs(overlap-visibility))


def obstruction():
    pi0 = loop(0.)[0]
    z, w = nodes(256)
    def free(k):
        return float(w@(1/(M0**2+k*k*z*(1-z))))
    return dict(strength=base(), Pi0=pi0, K0=1/base()-pi0, critical=1/pi0,
                multiplier=1/(pi0*base()), below=root(.99/pi0), above=root(1.01/pi0),
                ratios=[free(k/2)/free(k) for k in (.2, .1, .05)])
