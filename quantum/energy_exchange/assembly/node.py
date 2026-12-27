"""An empty launch band and an independent scattering-state check."""
from functools import lru_cache
from itertools import permutations, product
from math import acosh, ceil, exp, sinh
import numpy as np
from scipy.sparse import coo_matrix
from scipy.special import jv
from . import collision as c
from . import phase as p


def defect(theta, u):
    k = np.array([np.pi/2+theta/2, -np.pi/2+theta/2, -theta])
    E = -2*np.cos(k).sum()
    terms = []
    for order in permutations(k):
        v = 2*np.sin(order)
        coeff = np.prod([1-1j*u/(v[j]-v[i]) for i in range(3) for j in range(i+1, 3)])
        terms.append((order, coeff))
    scale = sum(abs(a) for _, a in terms)

    @lru_cache(None)
    def wave(r, s):
        x = sorted((r, s, 0))
        return sum(a*np.exp(1j*np.dot(q, x)) for q, a in terms)/scale

    def residual(r, s):
        h = (u*((r == s)+(r == 0)+(s == 0))-E)*wave(r, s)
        for t in (1, -1):
            h -= wave(r+t, s)+wave(r, s+t)+wave(r+t, s+t)
        return h

    pts = list(product(range(-5, 6), repeat=2))
    return dict(triple=abs(residual(0, 0)),
                elsewhere=max(abs(residual(i, j)) for i, j in pts if i or j),
                odd=max(abs(residual(i, j)-residual(-i, -j)) for i, j in pts),
                adjacent=2*abs(wave(0, 1)-wave(0, -1)))


def clean(n, theta, t):
    # Work in the orthonormal basis of unordered momentum triples, total P=0.
    z = p.launch(n, theta, t)
    F = np.fft.fft2(z, norm="ortho")
    i = np.arange(n)
    support = ((4*i//n) % 2 == 1) & (4*i % n != 0)
    x, y = np.where(support[:, None] & support & support[(-i[:, None]-i) % n])
    w = (-x-y) % n
    lo = np.minimum(np.minimum(x, y), w)
    hi = np.maximum(np.maximum(x, y), w)
    _, col, count = np.unique(n*lo+hi, return_inverse=True, return_counts=True)
    fac = 1/np.sqrt(count[col])
    g = np.zeros(len(count), complex)
    np.add.at(g, col, fac*F[x, y])

    # Require zero double amplitude and zero dimer amplitude at each spectator momentum.
    k = 2*np.pi*np.fft.fftfreq(n)
    K = k[(-w) % n]
    h = 4*np.cos(K/2)
    rho = h/(np.hypot(2, h)+2)
    b = (1-rho*rho)/(1+rho*rho-2*rho*np.cos(k[x]-K/2))
    r = np.searchsorted(i[support], w)
    m = int(support.sum())
    constraint = coo_matrix((np.r_[fac, fac*b], (np.r_[r, r+m], np.tile(col, 2))),
                            shape=(2*m, len(g))).tocsr()
    gram = (constraint@constraint.T).toarray()
    eigen, modes = np.linalg.eigh(gram)
    good = eigen > eigen[-1]*1e-12
    W = modes[:, good]/np.sqrt(eigen[good])
    for _ in range(2):
        g -= constraint.T@(W@(W.T@(constraint@g)))
    g /= np.linalg.norm(g)
    f = np.zeros_like(F)
    f[x, y] = g[col]*fac
    a = np.fft.ifft2(f, norm="ortho")
    checks = dict(forbidden=float(np.linalg.norm(f[~support])),
                  change=float(np.linalg.norm(a-z)), residual=float(np.linalg.norm(constraint@g)),
                  dim=len(g), rank=int(good.sum()), constraints=2*m)
    return np.ascontiguousarray(a), checks


def potential(n, change):
    v = c.diagonal(n, -2.)
    if change == "triple":
        v[0, 0] += 2
    elif change in ("up", "down"):
        for t in (1, -1):
            for i, j in ((t, t), (0, t), (t, 0)):
                v[i, j] += 2 if change == "up" else -2
    elif change != "plain":
        raise ValueError(change)
    if v.min() < -6 or v.max() > 0:
        raise ValueError("outside spectral enclosure")
    return v


def evolve(f, v, times):
    # For all four operators the spectrum lies in [-12,6].
    times = np.asarray(times)
    x = float(max(abs(times))*9)
    degree = ceil(1.15*x+45+3*x**(1/3))
    order = np.arange(degree+1)[:, None]
    coeff = 2.*(-1j)**(order % 4)*jv(order, 9*times)*np.exp(3j*times)
    coeff[0] /= 2
    first = (c.H(f, v, 1)+3*f)/9
    result = coeff[0, :, None, None]*f+coeff[1, :, None, None]*first
    c.recurrence(f.copy(), first, v, 1, -3., 9., coeff, result)
    alpha = acosh((degree+1)/x)
    bound = 2*exp(x*sinh(alpha)-(degree+1)*alpha)/(1-exp(-alpha))
    return result, bound


def test_packet(n, theta, t, change):
    a, prep = clean(n, theta, t)
    v = potential(n, change)
    modes = c.orbitals(n, -2)
    out, err = evolve(a, v, [t, 1.5*t, 2*t])
    checks = dict(tail=err, invariant=0., launch=prep["residual"], symmetry=0.)
    if t == 48 and n == 512 and theta == .55:
        back = evolve(out[-1], v, [-2*t])[0][0]
        checks["reverse"] = float(np.linalg.norm(back-a))
    series = {}
    d = c.coords(n)
    i, j = np.ogrid[:n, :n]
    for key, sign in (("even", 1), ("odd", -1)):
        rows = []
        for f in (a, *out):
            g = (f+sign*p.reflect(f))/np.sqrt(2)
            row = p.numbers(g, modes)
            row["energy"] = float(np.vdot(g, c.H(g, v, 1)).real)
            row["near"] = 3*c.norm2(g[abs(d) < 5])
            row["seam"] = c.norm2(g[abs(d) >= n//2-4])
            row["neighbour"] = 3*(abs(g[0, 1])**2+abs(g[0, -1])**2)
            rows.append(row)
            checks["invariant"] = max(checks["invariant"], abs(1-c.norm2(g)),
                                      abs(rows[0]["energy"]-row["energy"]))
            checks["symmetry"] = max(checks["symmetry"], np.linalg.norm(g-g.T),
                                     np.linalg.norm(g-g[-i, j-i]))
        checks["launch"] = max(checks["launch"], np.sqrt(rows[0]["projected"]+rows[0]["contact"]))
        series[key] = rows
    return dict(n=n, t=t, theta=theta, change=change, prep=prep, checks=checks, series=series,
                flags=[k for k, x in checks.items() if x > 2e-10])
