"""First variation on a reflected pair of total momenta, all relative modes."""
from math import pi, sqrt
from functools import lru_cache

import numpy as np
from scipy.optimize import brentq

from ...rule import PAIR
from ..poles import base
from . import contact

# log lapse, log strain, scalar coefficient, variation of volume on the contact.
METRIC = {"time": (1, 0, 0, True), "strain": (0, 1, 0, True),
          "frozen": (0, 1, 0, False), "bare": (1, 1, 0, True),
          "lapse": (1, 0, .5, True), "half": (1, 1, .5, True)}
TAGS = ("left", "mid", "right")


@lru_cache(None)
def source(q, mode):
    return contact.response(2, q, mode)


class Sector:
    """Neutral momentum k in the +Q/2 sector. Use reflected labels in the other."""
    def __init__(self, q, n, r, m, j):
        if q <= 0 or r % 2 or n % 2 or m not in (.2, .35) or j not in (-1, 1):
            raise ValueError("invalid standing pair")
        self.q, self.r, self.m, self.j = q, r, m, j
        h = self.h = 2*pi/(q*n)
        self.length = length = n*r*h
        self.t = t = 2*pi*np.fft.fftfreq(n*r)
        self.a_arg = h*q/2-t
        self.form = PAIR.filter(t)
        self.index = np.arange(len(t))
        a, b = [np.hypot(mass, PAIR.symbol(t)/h) for mass in PAIR.masses]
        w = self.form**2*(1/a+1/b)/(2*length)
        lam = (1+.01*j)/np.sum(w/((a+b)**2-PAIR.rest**2))
        self.a, self.b = np.hypot(m, PAIR.symbol(self.a_arg)/h), b
        self.edge = (self.a+self.b)**2
        self.s = np.sqrt((1/self.a+1/self.b)/(2*length))
        self.f = self.s*self.form
        x = PAIR.hop*lam*(2*h*np.sin(h*q/4))**2
        self.lam = lam*(1-x)
        self.dlam = lam*(1-2*x)
        s = brentq(lambda y: float(self.f@(self.f/(self.edge-y)))-1/self.lam,
                   0., self.edge.min()-1e-10, xtol=1e-15, rtol=1e-15)
        self.energy = sqrt(s)
        vector = self.f/(self.edge-s)
        self.vector = vector/np.linalg.norm(vector)

    def inputs(self, mode):
        if mode in METRIC:
            time, space, xi, active = METRIC[mode]
            volume = time+space
            return (time-space, volume if active else 0.,
                    [volume*m*m+time*xi*self.q**2 for m in (self.m, .8)])
        row = source(self.q, mode)
        charge = 0 if self.m == .2 else 1
        level = 0 if self.j == 1 else 1
        slopes = row["field"][0]
        delta = row["binding"][0][2*charge+level]
        return 0., delta/(base()*(1+self.j*.01)), [slopes[charge], slopes[2+level]]

    def terms(self, mode):
        diff, volume, mass = self.inputs(mode)
        # A final state i connects to exactly one reflected state per active leg.
        df = np.zeros_like(self.f)
        free = []
        for e, arg, step, v in ((self.a, self.a_arg, 0, mass[0]),
                                (self.b, self.t, self.r, mass[1])):
            other = (step-self.index) % len(e)
            # Do not wrap the link derivative at the zone edge. Half-cell
            # sampling supplies the sign when the momentum crosses that edge.
            link = PAIR.symbol(arg)*PAIR.symbol(arg-self.q*self.h)/self.h**2
            d2 = v+diff*(link+(e**2+e[other]**2)/2)
            de = d2/(e+e[other])
            dsum = (self.a+self.b)+(self.a+self.b)[other]
            free.append((other, de*dsum))
            ds = -de/(2*self.length*e*e[other]*(self.s+self.s[other]))
            # Project W^(-1/2) before filtering the neutral leg at contact.
            df[other] += self.form*(ds+diff*self.s[other]/2)
        return free, df, volume*self.dlam

    def shift(self, mode):
        free, df, dlam = self.terms(mode)
        u = self.vector
        overlap = u@self.f
        raw = sum(u@(v*u[j]) for j, v in free)
        raw -= dlam*overlap**2+2*self.lam*overlap*(df@u)
        return float(raw/(2*self.energy))

    def matrices(self, mode):
        free, df, dlam = self.terms(mode)
        outer = np.outer(self.f, self.f)
        flat = np.diag(self.edge)-self.lam*outer
        side = self.lam*np.outer(self.f, df)
        d = -dlam*outer-side-side.T
        for other, value in free:
            d[self.index, other] += value
        if np.max(abs(d-d.T)) > 1e-8:
            raise ArithmeticError("reflection failed")
        return flat, (d+d.T)/2


def static(q, n, r, mode, m=.2):
    branches = [Sector(q, n, r, m, j) for j in (1, -1)]
    a, b = [p.energy for p in branches]
    x, y = [p.shift(mode) for p in branches]
    if b <= a:
        raise ArithmeticError("lost level order")
    return dict(energies=[a, b], shifts=[x, y], mean=(x+y)/(a+b),
                gap=b-a, beat=(y-x)/(b-a))
