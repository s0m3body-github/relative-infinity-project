"""Direct neutral density ladder in 1+1. All momenta here are static unless specified."""
from dataclasses import dataclass
from math import pi
import numpy as np
from scipy.optimize import brentq
from .poles import A, B, base, loop, nodes, root


@dataclass
class Catalogue:
    particles: np.ndarray
    strengths: np.ndarray
    contact: np.ndarray
    legs: list
    masses: np.ndarray


def catalogue(extra=False):
    charges = [A, .35] if extra else [A]
    n = len(charges)
    species = np.array([*charges, B, B])
    strengths = base()*np.array([1.01, .99])
    contact = np.zeros((n+2, n+2))
    contact[:n, n:] = strengths
    contact[n:, :n] = strengths[:, None]
    legs = [(i, n+j) for i in range(n) for j in range(2)]
    masses = np.sqrt([root(contact[i, j], species[i], species[j]) for i, j in legs])
    return Catalogue(species, strengths, contact, legs, masses)


def bubble(m, k):
    x = k/(2*m)
    ratio = np.divide(np.arcsinh(x), x, out=np.ones_like(x), where=x != 0)
    return ratio/(4*pi*m*m*np.hypot(1., x))


def channels(c, loops):
    return loops[..., :-2].sum(axis=-1), loops[..., -2:]@(c.strengths**2)


def margins(c):
    def margin(r):
        x = r/(2*c.particles)
        ratio = np.divide(np.arcsin(x), x, out=np.ones_like(x), where=x != 0)
        a, b = channels(c, ratio/(4*pi*c.particles**2*np.sqrt(1-x*x)))
        return 1-np.sqrt(a*b)
    pole = brentq(margin, 0., 2*A-1e-10, xtol=2e-15)
    return dict(static=margin(0.), pole=pole, residual=abs(margin(pole)))


def triangle(a, b, s, k):
    ell, norm = loop(s, a, b)
    det = 4*a*a*b*b-(a*a+b*b-s)**2
    return ((s+b*b-a*a)*ell+(s+a*a-b*b+k*k/2)*bubble(a, k))/((det+b*b*k*k)*norm)


def parameters(a, b, s, k):
    z, w = nodes(320)
    d = a*a*z+b*b*(1-z)-s*z*(1-z)
    t = (.5*k[:, None]*z)**2
    root_t = np.sqrt(t/d)
    r = np.divide(np.arcsinh(root_t), root_t, out=np.ones_like(t), where=t != 0)
    first = r/np.sqrt(d*(d+t))
    second = (1/d+first)/(2*(d+t))
    return (second@(w*z))/loop(s, a, b)[1]


def vertices(c, k, form=triangle):
    g = np.zeros((len(k), len(c.legs), len(c.particles)))
    for n, ((i, j), m) in enumerate(zip(c.legs, c.masses)):
        for f, h in ((i, j), (j, i)):
            g[:, n, f] = form(c.particles[f], c.particles[h], m*m, k)/(2*np.hypot(m, k/2))
    return g


def numerator(c, a, b, scale):
    shape = np.shape(a)+c.contact.shape
    mat = np.broadcast_to(scale*c.contact, shape).copy()
    mat[..., :-2, :-2] = scale**2*b[..., None, None]
    mat[..., -2:, -2:] = (scale**2*a[..., None, None])*np.outer(c.strengths, c.strengths)
    return mat


def block(c, k, scale=1.):
    a, b = channels(c, bubble(c.particles, k[:, None]))
    return numerator(c, a, b, scale)/(1-scale**2*a*b)[:, None, None]


def direct(c, k, scale=1.):
    loops = bubble(c.particles, k[:, None])
    contact = scale*c.contact
    inverse = np.eye(len(c.particles))-contact*loops[:, None, :]
    return np.linalg.solve(inverse, np.broadcast_to(contact, inverse.shape))


def kernel(g, w):
    return -g@w@g.transpose(0, 2, 1)


def interaction(c, k):
    t = np.atleast_1d(k)
    potential = kernel(vertices(c, t), direct(c, t))
    return potential[0] if np.ndim(k) == 0 else potential


def critical(c):
    """Tune the neutral channel only. Use the analytic derivative at zero transfer."""
    b0 = bubble(c.particles, 0.)
    a, b = channels(c, b0)
    da, db = channels(c, -b0/(6*c.particles**2))
    factor = 1/np.sqrt(a*b)
    slope = -factor**2*(da*b+a*db)
    g = vertices(c, np.array([0.]))[0]/c.masses[:, None]
    residue = (g@numerator(c, a, b, factor)@g.T)/slope
    eigen = np.linalg.eigvalsh(np.eye(len(b0))-1.01*factor*c.contact*np.sqrt(np.outer(b0, b0)))
    return dict(factor=factor, slope=slope, residue=residue.tolist(),
                spread=np.ptp(residue)/residue.max(), beyond=eigen[0])


def derivative_error(c):
    """Change one bare mass squared at fixed coupling in the external leg only."""
    error = 0.
    h = 1e-6
    for (i, j), m in zip(c.legs, c.masses):
        for f, g in ((i, j), (j, i)):
            a, b = c.particles[[f, g]]
            hi, lo = [root(c.contact[i, j], np.sqrt(a*a+t), b) for t in (h, -h)]
            error = max(error, abs((hi-lo)/(2*h*triangle(a, b, m*m, 0.))-1))
    return error
