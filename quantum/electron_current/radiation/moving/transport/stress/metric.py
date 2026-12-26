"""Static diagonal metric at fixed coordinate pitch with the original contact and filter."""
from math import exp, pi

import numpy as np
from scipy.linalg import eigh

from .rule import PAIR
from .spectrum import Ring, multiplication


class MetricRing(Ring):
    """The lapse, strain and conformal tests share the same nonlinear pole solver."""

    def __init__(self, q, n, periods, source):
        super().__init__(q, n, periods)
        if source not in ("lapse", "strain", "both"):
            raise ValueError(source)
        self.source = source
        self.sum = 2 if source == "both" else 1
        self.difference = {"lapse": 1, "strain": -1, "both": 0}[source]

    def weight(self, sigma):
        return multiplication(np.exp(-self.difference*sigma))

    def interaction(self, sigma, law, correction):
        return super().interaction(.5*self.sum*sigma, law, correction)

    def stability(self, d, xi, correction):
        if xi or correction:
            raise ValueError("This test specifies only a minimal metric and the frozen contact")
        # H and W each dominate exp(-2d) times their flat forms. Two Green
        # functions at imaginary frequency then cost at most exp(4d).
        if 4*PAIR.hop*self.h**2*self.lam*exp(2*d) >= 1:
            raise ArithmeticError("lost global contact positivity")
        return exp(-2*d)/self.lam - exp(4*d)*self.zero

    def products(self, sigma, xi):
        n = self.n
        r = self.periods
        weight = self.weight(sigma)
        volume = multiplication(np.exp(self.sum*sigma))
        # Origin is a site, not a link. Include the half-cell phase of D on both sides.
        phase = 2*pi*(np.arange(n)+.5)/n
        links = np.exp(self.difference*sigma[0]*np.cos(phase))
        idx = np.arange(n)
        shift = (np.fft.fft(links)/n)[idx[:, None]-idx]
        columns = np.empty((n, r*n*n))
        thresholds = np.empty(r*n*n)

        def waves(leg, bloch):
            t = 2*pi*(np.fft.fftfreq(n)+bloch/n)
            grad = 1j*np.exp(.5j*t)*PAIR.symbol(t)/self.h
            stiffness = grad.conj()[:, None]*shift*grad
            if np.max(abs(stiffness.imag)) > 1e-10:
                raise ArithmeticError("link phase violates parity")
            op = stiffness.real + PAIR.masses[leg]**2*volume
            energy, modes = eigh(op, weight)
            if energy[0] <= 0 or np.max(abs(modes.T@weight@modes-np.eye(n))) > 1e-10:
                raise ArithmeticError("invalid physical modes")
            if leg == 1:
                modes *= PAIR.filter(t)[:, None]
            return np.sqrt(energy), np.fft.ifft(modes, axis=0)*n

        for j in range(r):
            a, x = waves(0, .5-j/r)
            b, y = waves(1, j/r)
            product = np.fft.fft(x[:, :, None]*y[:, None, :], axis=0)/n
            if np.max(abs(product.imag)) > 1e-11:
                raise ArithmeticError("lost real contact")
            scale = np.sqrt((1/a[:, None]+1/b)/(2*self.length))
            pos = slice(j*n*n, (j+1)*n*n)
            columns[:, pos] = (product.real*scale).reshape(n, -1)
            thresholds[pos] = ((a[:, None]+b)**2).ravel()
        return columns, thresholds
