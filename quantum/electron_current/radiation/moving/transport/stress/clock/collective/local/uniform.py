"""Spectral design with one pinning frequency for the whole layer."""
from math import asin
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.sparse import diags
from . import chain


class Adaptive(chain.Chain):
    def design(self):
        n, m = self.n, self.m
        radii = np.arange(6*n, 10*n+1)/n
        links = self.L[:m, :m].toarray()-np.diag(self.spring)
        nodes = np.arange(6*n-1, 10*n)
        D = -self.L[m+nodes, :m].toarray()/self.scale[0]
        lo = np.minimum.outer(radii, radii)
        hi = np.maximum.outer(radii, radii)

        def green(mu, w):
            if mu == w == 0:
                return lo/n
            k = 2*n*np.arcsin(np.sqrt(complex(w*w-mu*mu))/(2*n))
            return (np.sin(k*lo)*np.exp(1j*k*hi)/(n*n*np.sin(k/n))).real

        def relaxed(w):
            # D acts on mass-normalized displacements, but has the field
            # normalization stripped off. Restore it on BOTH legs.
            G = sum(s*s*green(mu, w) for mu, s in zip(self.mat["mu"], self.scale))
            return links-D.T@G@D

        def shape(w):
            e, v = eigh(relaxed(w), subset_by_index=[0, 0])
            return e[0], v[:, 0]*np.sign(self.root@v[:, 0])

        def outgoing(w):
            k = 2*n*asin(w/(2*n))
            return np.sin(k*radii)@(D@shape(w)[1])

        flat = self.root/np.linalg.norm(self.root)
        unsupported = flat@relaxed(0.)@flat
        w = brentq(outgoing, .55, .58, xtol=2e-15)
        value, x = shape(w)
        kappa = w*w-value
        source = D@x
        field = np.zeros((len(self.beta), self.dim))
        for i, mu in enumerate(self.mat["mu"]):
            line = field[i]
            line[nodes] = self.scale[i]*(green(mu, w)@source)
            k = 2*n*np.arcsin(np.sqrt(complex(w*w-mu*mu))/(2*n))
            line[:nodes[0]] = line[nodes[0]]*(np.sin(k*np.arange(1, 6*n)/n)/np.sin(6*k)).real
            line[10*n:] = line[nodes[-1]]*np.exp(1j*k*np.arange(1, self.dim-10*n+1)/n).real
        shift = w-self.omega
        profile = x/self.root
        profile /= flat@x/np.linalg.norm(self.root)
        # Reuse the original work integrator with the new uniform pinning.
        self.L += diags(np.r_[kappa-self.spring, np.zeros(self.dim*len(field))])
        floor = self.floor+kappa-max(self.spring)
        previous = self.mean
        self.mean = kappa
        self.omega = w
        self.theta = 2*asin(w*self.dt/2)
        self.spring[:] = kappa
        self.mode = np.r_[x, field.ravel()]
        self.mode /= np.linalg.norm(self.mode)
        return dict(omega=w, shift=shift, kappa=kappa, old=previous, unsupported=unsupported,
                    profile=profile.tolist(), spread=np.ptp(profile), floor=floor, residual=self.residual(),
                    outgoing=outgoing(w))

    def transfer(self, kappa):
        delta = diags(np.r_[np.full(self.m, kappa-self.mean), np.zeros(len(self.mode)-self.m)])
        original = self.L
        self.L = original+delta
        try:
            return self.evolve("profile")
        finally:
            self.L = original


def trial(kind, variant, held, n):
    s = Adaptive(kind, variant, held, n)
    ref = Adaptive("local", "shared", 0, n)
    pin = ref.design()["kappa"]
    base = s.design()
    own = s.evolve("profile")
    fixed = s.transfer(pin)
    flags = []
    if (base["unsupported"] >= 0 or base["floor"] <= 0 or base["spread"] <= 1e-9 or
            abs(base["shift"]) <= 1e-10 or base["residual"] >= 1e-8):
        flags.append("static")
    if own["leak"] >= 1e-8 or max(own["defect"], fixed["defect"]) >= 1e-8:
        flags.append("motion")
    return dict(**base, own=own, pin=pin, fixed=fixed, kind=kind, variant=variant, held=held, n=n, flags=flags)
