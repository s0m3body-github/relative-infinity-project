"""An occupation-dependent matrix element. No access to momentum during evolution."""
from functools import lru_cache
from itertools import permutations, product
from math import acosh, ceil, exp, sinh
import numpy as np
from numba import njit
from scipy.special import jv
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import expm_multiply
from . import collision as c
from . import phase as p

LAWS = dict(plain=(1., 0.), shift=(1., 2.), hop=(np.sqrt(2.), 0.))
STEPS = ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1))


def residual(e, total, u, law):
    g, w = LAWS[law]
    return g*g*(2*u*u/(e-2*np.cos(total)))+(1-g*g)*(3*u-e)+w


def local(k, u, law):
    # Direct action on the three positions, including arbitrary total momentum.
    g, w = LAWS[law]
    e = -2*np.cos(k).sum()
    terms = []
    for q in permutations(k):
        v = 2*np.sin(q)
        a = np.prod([1-1j*u/(v[j]-v[i]) for i in range(3) for j in range(i+1, 3)])
        terms.append((q, a))

    @lru_cache(None)
    def wave(x):
        amplitude = sum(a*np.exp(1j*np.dot(q, sorted(x))) for q, a in terms)/6
        return amplitude/g if len(set(x)) == 1 else amplitude

    def defect(x):
        triple = len(set(x)) == 1
        pairs = sum(x[i] == x[j] for i in range(3) for j in range(i+1, 3))
        d = (u*pairs+w*triple-e)*wave(x)
        for i, step in product(range(3), (-1, 1)):
            y = list(x)
            y[i] += step
            d -= (g if triple or len(set(y)) == 1 else 1)*wave(tuple(y))
        return d

    value = g*defect((0, 0, 0))
    target = residual(e, sum(k), u, law)
    return dict(u=u, k=k, energy=e, law=law, actual=value.real, predicted=target,
                error=abs(value-target), elsewhere=max(abs(defect((r, s, 0)))
                for r, s in product(range(-3, 4), repeat=2) if r or s))


def packet(n, t, e0, width, odd=False):
    a = p.launch(n, .4, t)
    f = np.fft.fft2(a-p.reflect(a) if odd else a+p.reflect(a), norm="ortho")
    i = np.arange(n)
    e = -2*np.cos(2*np.pi*i/n)
    E = e[:, None]+e+e[(-i[:, None]-i) % n]
    f *= np.exp(-.25*((E-e0)/width)**2)
    f /= np.sqrt(c.norm2(f))
    w = abs(f)**2
    mean = (w*E).sum()
    values = dict(mean=mean, spread=np.sqrt((w*(E-mean)**2).sum()),
                  second=(w*(E+2)**2).sum(), fourth=(w*(E+2)**4).sum())
    return np.ascontiguousarray(np.fft.ifft2(f, norm="ortho")), values


def operator(a, v, g):
    h = c.H(a, v, 1)
    for i, j in STEPS:
        h[0, 0] -= (g-1)*a[i, j]
        h[i, j] -= (g-1)*a[0, 0]
    return h


@njit
def action(prev, now, v, g, mid, step, coeff, out):
    n = len(now)
    for order in range(2, len(coeff)):
        for i in range(n):
            ip, im = (0 if i+1 == n else i+1), (n-1 if i == 0 else i-1)
            for j in range(n):
                jp, jm = (0 if j+1 == n else j+1), (n-1 if j == 0 else j-1)
                z = (v[i, j]-mid)*now[i, j]-now[ip, j]-now[im, j]-now[i, jp]-now[i, jm]
                prev[i, j] = step*(z-now[ip, jp]-now[im, jm])-prev[i, j]
        for x, y in STEPS:
            prev[0, 0] -= step*(g-1)*now[x, y]
            prev[x, y] -= step*(g-1)*now[0, 0]
        for m in range(coeff.shape[1]):
            z = coeff[order, m]
            if z != 0:
                for i in range(n):
                    for j in range(n):
                        out[m, i, j] += z*prev[i, j]
        prev, now = now, prev


def propagate(a, law, times):
    g, w = LAWS[law]
    v = c.diagonal(len(a), -2.)
    v[0, 0] += w
    # Row sums at a triple, at a neighbour, and at other sites.
    low = min(-6+w-6*g, -2-5-g, -8.)
    high = max(-6+w+6*g, -2+5+g, 6.)
    mid, scale = (high+low)/2, (high-low)/2
    times = np.asarray(times)
    x = float(max(abs(times))*scale)
    degree = ceil(1.15*x+45+3*x**(1/3))
    order = np.arange(degree+1)[:, None]
    coeff = 2.*(-1j)**(order % 4)*jv(order, scale*times)*np.exp(-1j*mid*times)
    coeff[0] /= 2
    first = (operator(a, v, g)-mid*a)/scale
    result = coeff[0, :, None, None]*a+coeff[1, :, None, None]*first
    action(a.copy(), first, v, g, mid, 2/scale, coeff, result)
    alpha = acosh((degree+1)/x)
    bound = 2*exp(x*sinh(alpha)-(degree+1)*alpha)/(1-exp(-alpha))
    return result, bound


def direct(n, law):
    g, w = LAWS[law]
    h = lil_matrix((n*n, n*n))
    for i, j in product(range(n), repeat=2):
        r = n*i+j
        h[r, r] = -2*((i == j)+(i == 0)+(j == 0))+w*(r == 0)
        for x, y in STEPS:
            q = n*((i+x) % n)+(j+y) % n
            h[r, q] = -g if q == 0 or r == 0 else -1
    a = np.exp(1j*np.arange(n*n)**2).reshape(n, n)/n
    x = expm_multiply(-1.7j*h.tocsr(), a.ravel())
    y = propagate(a, law, [1.7])[0][0]
    return float(np.linalg.norm(x-y.ravel()))


def trial(n, t, e0, width, law):
    a, energy = packet(n, t, e0, width)
    out, err = propagate(a, law, [1.5*t, 2*t])
    modes = c.orbitals(n, -2)
    g, w = LAWS[law]
    v = c.diagonal(n, -2.)
    v[0, 0] += w
    rows = []
    checks = dict(tail=err, invariant=0.)
    for z in (a, *out):
        r = p.numbers(z, modes)
        r["seam"] = c.norm2(z[abs(c.coords(n)) >= n//2-4])
        r["energy"] = float(np.vdot(z, operator(z, v, g)).real)
        rows.append(r)
        checks["invariant"] = max(checks["invariant"], abs(1-c.norm2(z)), abs(rows[0]["energy"]-r["energy"]))
    if t == 72 and width == .12:
        back = propagate(out[-1], law, [-2*t])[0][0]
        checks["reverse"] = float(np.linalg.norm(back-a))
    return dict(n=n, t=t, e0=e0, width=width, law=law, trace=rows, energy=energy,
                checks=checks, flags=[k for k, x in checks.items() if x > 2e-10])
