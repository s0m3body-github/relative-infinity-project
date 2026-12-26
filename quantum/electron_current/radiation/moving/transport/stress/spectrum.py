"""Finite conformal field. Solve both standing-wave poles from one-body eigenmodes.

No linear-response or benchmark module is imported here. Fourier labels are
retained throughout. All matrix products use the full finite reciprocal basis.
"""
from math import exp, pi, sqrt

import numpy as np
from scipy.optimize import brentq

from .rule import PAIR


def multiplication(values):
    """Matrix of a real, even site function in a single crystal-momentum sector."""
    coeff = np.fft.fft(values)/len(values)
    if np.max(abs(coeff.imag)) > 1e-12:
        raise ValueError("the origin must preserve reflection symmetry")
    idx = np.arange(len(values))
    return coeff.real[idx[:,None]-idx]


class Ring:
    def __init__(self,q,n,periods):
        if q <= 0 or n < 4 or n%2 or periods < 2 or periods%2:
            raise ValueError("require a nonzero transfer, a half-period and the zone boundary")
        self.q,self.n,self.periods = q,n,periods
        self.h = 2*pi/(q*n)
        self.length = self.h*n*periods
        self.cosine = np.cos(2*pi*np.arange(n)/n)
        # One flat rest calibration on exactly this periodic lattice.
        t = 2*pi*np.fft.fftfreq(n*periods)
        a,b = [np.hypot(m,PAIR.symbol(t)/self.h) for m in PAIR.masses]
        weight = PAIR.filter(t)**2*(1/a+1/b)/(2*self.length)
        self.lam = 1/float(np.sum(weight/((a+b)**2-PAIR.rest**2)))
        self.zero = float(np.sum(weight/(a+b)**2))
        self.kr = 2*pi*(np.fft.fftfreq(n)+.5/n)
        # Total harmonic j has P=(j+1/2)Q. Reflection sends j to -1-j.
        ident = np.eye(n)[:,:n//2]
        self.parity = [(ident+sign*ident[::-1])/sqrt(2) for sign in (1,-1)]

    def interaction(self,sigma,law,correction):
        h = self.h
        l = self.lam*multiplication(np.ones(self.n) if law=="frozen" else np.exp(2*sigma))
        k2 = (2*np.sin(self.kr/2)/h)**2
        operator = l-PAIR.hop*h**4*((l*k2)@l)
        if np.linalg.eigvalsh(operator)[0] <= 0:
            raise ArithmeticError("nonpositive interaction")
        inverse = np.linalg.inv(operator)
        if law=="matched":
            inverse += correction*h*h*multiplication(1-np.exp(-2*sigma))
        return inverse

    def stability(self,d,xi,correction):
        # Positive resolvent bound. The flat zero-energy maximum is at P=0.
        c = exp(-2*d)-abs(xi)*self.q**2*d/min(PAIR.masses)**2
        inverse_floor = exp(-2*d)/self.lam-abs(correction)*self.h**2*(exp(2*d)-1)
        if c<=0 or inverse_floor<=0:
            raise ArithmeticError("lost static lower bound")
        return inverse_floor-self.zero*c**(-1.5)

    def products(self,sigma,xi):
        """Columns are charged/filtered-neutral products at fixed total Bloch momentum."""
        n,r = self.n,self.periods
        columns = np.empty((n,r*n*n))
        thresholds = np.empty(r*n*n)
        potentials = [multiplication(m*m*np.exp(2*sigma)+xi*self.q**2*sigma)
                      for m in PAIR.masses]
        def waves(leg,bloch):
            t = 2*pi*(np.fft.fftfreq(n)+bloch/n)
            op = np.diag((PAIR.symbol(t)/self.h)**2)+potentials[leg]
            energy,vectors = np.linalg.eigh(op)
            if energy[0]<=0:
                raise ArithmeticError("nonpositive constituent mode")
            if leg==1:
                vectors *= PAIR.filter(t)[:,None]
            return np.sqrt(energy),np.fft.ifft(vectors,axis=0)*n

        for j in range(r):
            a,x = waves(0,.5-j/r)
            b,y = waves(1,j/r)
            d = a[:,None]+b
            # The two Bloch phases sum to the pair phase, leaving a cyclic convolution.
            z = np.fft.fft(x[:,:,None]*y[:,None,:],axis=0)/n
            if np.max(abs(z.imag))>1e-11:
                raise ArithmeticError("complex contact coefficient")
            weight = np.sqrt((1/a[:,None]+1/b)/(2*self.length))
            pos = slice(j*n*n,(j+1)*n*n)
            columns[:,pos] = (z.real*weight).reshape(n,-1)
            thresholds[pos] = (d*d).ravel()
        return columns,thresholds

    def solve(self,epsilon,law,correction=0.):
        if law not in ("bare","half","frozen","matched"):
            raise ValueError(law)
        if (law=="matched") != bool(correction):
            raise ValueError("matching coefficient and law disagree")
        xi = .5 if law=="half" else 0.
        sigma = epsilon*self.cosine
        margin = self.stability(abs(epsilon),xi,correction)
        if margin<=0:
            raise ArithmeticError("uncertified static background")
        inverse = self.interaction(sigma,law,correction)
        columns,d2 = self.products(sigma,xi)
        top = float(d2.min())
        out = dict(epsilon=epsilon,threshold=sqrt(top),margin=margin)
        for label,basis in zip(("even","odd"),self.parity,strict=True):
            mat = basis.T@inverse@basis
            c = basis.T@columns
            def values(s):
                return np.linalg.eigvalsh(mat-(c/(d2-s))@c.T)
            # Below threshold this kernel decreases in quadratic-form order.
            # The next eigenvalue must stay positive at the first zero.
            lo,hi = 0.,top-1e-8
            if not values(lo)[0]>0>values(hi)[0]:
                raise ArithmeticError("lost the bound branch")
            s = brentq(lambda z: values(z)[0],lo,hi,xtol=1e-15,rtol=1e-15)
            spectrum = values(s)
            if spectrum[1]<=1e-6 or abs(spectrum[0])>1e-8:
                raise ArithmeticError("unresolved pole")
            out[label] = sqrt(s)
            out[label+"_next"] = float(spectrum[1])
            out[label+"_residual"] = float(spectrum[0])
        return out
