"""Scalar pair in the lattice frame. All solver integrations use dk/(2 pi)."""
from functools import lru_cache
from math import hypot, pi, sqrt

import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre

from .precision import coefficients


def band(p, h, order):
    """Signed K and its first derivative."""
    u = np.sin(h*p/2)
    c, d = (1/6 if order >= 4 else 0.), (3/40 if order == 6 else 0.)
    return (2*u*(1+c*u**2+d*u**4)/h,
            np.cos(h*p/2)*(1+3*c*u**2+5*d*u**4))


@lru_cache(None)
def zone(inv, n):
    # Narrow panels at the poles. Geometrically growing panels in the tails.
    x, w = roots_legendre(n)
    edges = list(np.arange(0., 2.0625, .0625))
    while 2*edges[-1] < pi*inv:
        edges.append(2*edges[-1])
    edges.append(pi*inv)
    edges = np.array([-t for t in edges[:0:-1]]+edges)
    half = np.diff(edges)[:, None]/2
    return ((edges[:-1, None]+half*(1+x)).ravel(), (half*w/(2*pi)).ravel())


def triangle(Q, n=240):
    """Continuum scalar reference for m1=.2, m2=.8, M=.98, Eqs. 4.9–4.11."""
    u, w = roots_legendre(n)
    z = ((1+u)/2)[:, None]
    b = z*(1-z)
    a = z*.2**2+(1-z)*.8**2-b*.98**2
    return float(np.sum(w[:, None]*w*b/(a+Q**2*z*z*(1-u*u)/4)**2) /
                 (2*np.sum(w[:, None]*b/a**2)))


def below(den, weight, level, time=0.):
    def secular(s):
        return np.sum(weight/(den-s))-level-time*s
    top = np.nextafter(den.min(), 0.)
    if not secular(0.) < 0 < secular(top):
        raise ValueError("no positive bound pole")
    return brentq(secular, 0., top, xtol=2e-16, rtol=1e-15)


class Pair:
    """One fixed calibration. Mass changes leave h and all bare constants fixed."""
    def __init__(self, m, binding, inv, order, term="plain", n=32):
        self.masses = (m, 1-m)
        self.M, self.h, self.order = 1-binding, 1/inv, order
        self.k, self.w = zone(inv, n)
        A, T = map(float, coefficients())
        spatial, temporal = {"plain": (0., 0.), "space": (A, 0.), "opposite": (-A, 0.),
                             "both": (A, T)}[term]
        self.space = (spatial-temporal)*self.h**4
        self.time = temporal*self.h**4
        a, b = self.bands(0.)
        self.lam = 1/(np.sum(self.w*(1/a+1/b)/(2*((a+b)**2-self.M**2)))
                      - self.time*self.M**2)

    def bands(self, p, masses=None):
        x, y = masses or self.masses
        return (np.hypot(x, band(p-self.k, self.h, self.order)[0]),
                np.hypot(y, band(self.k, self.h, self.order)[0]))

    def link(self, p):
        return band(p, self.h, 2)[0]**2

    def energy(self, p, masses=None, lam=None):
        a, b = self.bands(p, masses)
        target = 1/(self.lam if lam is None else lam) + self.space*self.link(p)
        return sqrt(below((a+b)**2, self.w*(1/a+1/b)/2, target, self.time))

    def derivatives(self, p, E, frozen=False):
        a, b = self.bands(p)
        d = a+b
        r = d*d-E*E
        z = self.w*(1/a+1/b)/(2*r*r)
        den = 2*E*(z.sum()-self.time)
        if den <= 0 or r.min() <= 0:
            raise ValueError("bad residue or pole")
        def weight(omega):
            return 2*d*z if frozen else 2*d*z+self.w/(2*omega**2*r)
        m1, m2 = self.masses
        K, kp = band(p-self.k, self.h, self.order)
        k, v = band(p, self.h, 2)
        speed = (np.sum(weight(a)*K*kp/a)+2*self.space*k*v)/den
        return (np.array([np.sum(weight(a)*m1/a), np.sum(weight(b)*m2/b),
                          -1/self.lam**2])/den, float(speed))

    def perturb(self, p):
        # A separate pole solve for every intervention, including at rest.
        def shifted(i, step):
            params = [*self.masses, self.lam]
            params[i] += step
            return self.energy(p, tuple(params[:2]), params[2])
        step = 2e-5
        return np.array([(shifted(i, -2*step)-8*shifted(i, -step)+8*shifted(i, step)
                          -shifted(i, 2*step))/(12*step) for i in range(3)])

    def matched(self, v):
        def difference(p):
            k, slope = band(p, self.h, self.order)
            return k*slope/hypot(self.M, k)-v
        # The reference group velocity increases through this bracket on this grid.
        if difference(0.) > 0 or difference(2.) < 0:
            return None
        p = brentq(difference, 0., 2.)
        return self.M/hypot(self.M, band(p, self.h, self.order)[0])

    def state(self, p):
        E = self.energy(p)
        dm, v = self.derivatives(p, E)
        rates = dm/self.derivatives(0., self.M)[0]
        direct = self.perturb(p)/self.perturb(0.)
        point = hypot(self.M, band(p, self.h, self.order)[0])
        return dict(p=p, energy=E, speed=v, rates=rates.tolist(), direct=direct.tolist(),
                    probe_error=float(max(abs(direct-rates))), split=float(rates[0]-rates[1]),
                    residuals=(rates-self.M/E).tolist(), matched=self.matched(v),
                    point=self.M/point, dE_lattice=E-point, dE_continuum=E-hypot(self.M, p))

    def controls(self, p):
        def fitted(q):
            a, b = self.bands(q)
            target = hypot(self.M, band(q, self.h, self.order)[0])
            w = self.w/(a+b-target)**2
            return np.array([np.sum(w*m/x) for m, x in zip(self.masses, (a, b))])/w.sum()
        def forward(q, level=None):
            a, b = self.bands(q)
            w = self.w/(4*a*b)
            E = self.M if level is None else below(a+b, w, level)
            gap = a+b-E
            z = w/gap**2
            rates = [np.sum(z*m/x*(1+gap/x))/z.sum() for m, x in zip(self.masses, (a, b))]
            return np.sum(w/gap), E, np.array(rates)
        value, _, base = forward(0.)
        _, E, moving = forward(p, value)
        frozen = self.derivatives(p, self.energy(p), True)[0]/self.derivatives(0., self.M, True)[0]
        return dict(fit=(fitted(p)/fitted(0.)).tolist(), frozen=frozen[:2].tolist(),
                    forward=[E, *(moving/base).tolist()])

    def current(self, Q, rest=False):
        """Integrate all six time orderings. No component is solved from continuity."""
        if rest:
            p = 0.
            pp = brentq(lambda q: q*q-(self.energy(q)-self.M)**2-Q*Q, Q, 2*Q) if Q else 0.
        else:
            p, pp = -Q/2, Q/2
        E, Ep = self.energy(p), self.energy(pp)
        q, omega = pp-p, Ep-E
        a, b = self.bands(p)
        c, _ = self.bands(pp)
        def external(x, e):
            phi = np.sqrt((1/x+1/b)/2)/((x+b)**2-e**2)
            return phi, np.sum(self.w*phi*phi)
        y, left = external(a, E)
        z, right = external(c, Ep)
        residue = sqrt((left-self.time)*(right-self.time))
        overlap = np.sum(self.w*y*z)/sqrt(left*right)
        scalar, time = 0., 0.
        for sign in (-1, 1):
            u = 1/(a+b-sign*E)
            same = u/(c+b-sign*Ep)
            opposite = (u+1/(c+b+sign*Ep))/(a+c+sign*omega)
            scalar += same+opposite
            time += sign*((a+c)*same+(a-c)*opposite)
        w = self.w/(8*a*b*c)
        rho = np.sum(w*time)
        div = np.sum(w*scalar*(c*c-a*a))
        bare = omega*rho-div
        rho -= self.time*(E+Ep)
        div += self.space*(self.link(pp)-self.link(p))
        return dict(q=q, omega=omega, overlap=float(overlap), form=float(rho/((E+Ep)*residue)),
                    bare=float(bare/residue), ward=float((omega*rho-div)/residue),
                    link_current=float(div/(band(q, self.h, 2)[0]*residue)) if q else 0.)
