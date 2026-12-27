"""An internal state toggles when the carrier moves. Every spin term uses one visitor."""
import numpy as np
from numba import njit
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import expm_multiply
from . import write, swap
from .. import collision as c


@njit
def link(out, a, step, visitor, i, j, q, k, l):
    # Undirected correction I-S to a negative hopping. M spin is index zero.
    x = step*(a[q, 0, k, l]-a[q, visitor, k, l])
    y = step*(a[0, 0, i, j]-a[0, visitor, i, j])
    out[0, 0, i, j] += x
    out[0, visitor, i, j] -= x
    out[q, 0, k, l] += y
    out[q, visitor, k, l] -= y


@njit
def update(prev, a, v, fault, mid, step):
    n = len(v)
    for q in range(2):
        for s in range(3):
            f, g, dest = a[q, s], a[1-q, s], prev[q, s]
            for i in range(n):
                im, ip = (i-1 if i else n-1), (i+1 if i+1 < n else 0)
                for j in range(n):
                    jm, jp = (j-1 if j else n-1), (j+1 if j+1 < n else 0)
                    z = (v[i, j]-mid)*f[i, j]-f[im, j]-f[ip, j]-f[i, jm]-f[i, jp]
                    dest[i, j] = step*(z-g[im, jm]-g[ip, jp]-fault*g[i, j])-dest[i, j]
    for x in range(n):
        for d in (-1, 1):
            t = (x+d) % n
            link(prev, a, step, 1, 0, x, 0, d, x)
            link(prev, a, step, 2, x, 0, 0, x, d)
            link(prev, a, step, 1, 0, x, 1, d, t)
            link(prev, a, step, 2, x, 0, 1, t, d)


def apply(a, v, fault):
    y = np.zeros_like(a)
    update(y, a, v, fault, 0., 1.)
    return y


def move(state, v, fault, t):
    # Visitor hops have norm 1. Carrier hops have norm at most 2.
    width = 8+abs(fault)
    mid, scale, coeff, tail = write.expansion(v.min()-width, v.max()+width, [t])
    prev = state.copy()
    now = (apply(state, v, fault)-mid*state)/scale
    result = coeff[0, 0]*prev+coeff[1, 0]*now
    for z in coeff[2:, 0]:
        update(prev, now, v, fault, mid, 2/scale)
        if z:
            result += z*prev
        prev, now = now, prev
    return result, tail


def free(t):
    # Free carrier initially at a site. Every hop interchanges the two states.
    n = 128
    h = lil_matrix((2*n, 2*n))
    for j in range(2*n):
        for d in (1, -1):
            h[j, (1-j//n)*n+(j+d) % n] = -1
    a = np.zeros((2, n))
    a[:, 0] = 1/np.sqrt(2)
    y = expm_multiply(-1j*t*h.tocsr(), a.ravel()).reshape(2, n)
    return float((abs(y)**2@c.coords(n)**2).sum())


def explicit(n, u, fault):
    # All three coordinates, no relative-motion or incident-state assumptions.
    shape = 2, 3, n, n, n
    dim = int(np.prod(shape))
    h = lil_matrix((dim, dim))
    def index(q, s, x):
        return np.ravel_multi_index((q, s, *x), shape)
    for j in range(dim):
        q, s, *x = np.unravel_index(j, shape)
        h[j, j] = u*sum(int(x[a] == x[b]) for a, b in ((0, 1), (0, 2), (1, 2)))
        h[j, index(1-q, s, x)] = -fault
        for slot in range(3):
            for d in (-1, 1):
                y = x.copy()
                y[slot] = (y[slot]+d) % n
                r = q ^ int(slot == 0)
                k = index(r, s, y)
                h[j, k] -= 1
                for i in (1, 2):
                    before = q == 0 and x[0] == x[i]
                    after = r == 0 and y[0] == y[i]
                    if before != after and s in (0, i):
                        h[j, k] += 1
                        h[j, index(r, i-s, y)] -= 1
    z = np.exp(1j*np.arange(6*n*n)**2).reshape(2, 3, n, n)/(np.sqrt(6)*n)
    r, x, y = np.ogrid[:n, :n, :n]
    def lift(a):
        return (a[:, :, x-r, y-r]/np.sqrt(n)).ravel()
    out = move(z, c.diagonal(n, u), fault, 1.47)[0]
    ref = expm_multiply(-1.47j*h.tocsr(), lift(z))
    return float(np.linalg.norm(ref-lift(out)))


def trial(n, t, u, fault=0., reverse=False):
    a, prep = swap.launch(n, t, .55, .075, 1., 0)
    state = np.zeros((2, 3, n, n), complex)
    state[:, 0] = a/np.sqrt(2)
    v = c.diagonal(n, u)
    out, tail = move(state, v, fault, 2*t)
    checks = dict(tail=tail, support=np.sqrt(prep["removed_contact"]+prep["forbidden"]))
    if reverse:
        back = move(out, v, fault, -2*t)[0]
        checks["reverse"] = np.sqrt(c.norm2(back-state))
        del back
    plain = out.sum(axis=1)
    checks["aligned"] = max(np.sqrt(c.norm2(plain[0]-plain[1])), abs(c.norm2(plain)-1))
    if u == 0.:
        f = -2*np.cos(2*np.pi*np.arange(n)/n)
        e = f[:, None]+f+f[np.add.outer(np.arange(n), np.arange(n)) % n]-fault
        ref = np.fft.ifft2(np.fft.fft2(a)*np.exp(-2j*t*e))
        checks["free"] = np.sqrt(c.norm2(ref-np.sqrt(2)*plain[0]))
    def parity(z, sign):
        return (z+sign*np.stack([swap.reflect(r) for r in z]))/np.sqrt(2)
    row = {}
    for key, sign in (("even", 1), ("odd", -1)):
        z, start = parity(out, sign), parity(state, sign)
        energy = np.vdot(z, apply(z, v, fault)).real
        checks[key] = max(abs(energy-np.vdot(start, apply(start, v, fault)).real),
                          abs(c.norm2(z)-1), np.sqrt(c.norm2(z[:, 0]-z[:, 0].transpose(0, 2, 1))),
                          np.sqrt(c.norm2(z[:, 1]-z[:, 2].transpose(0, 2, 1))))
        row[key] = dict(raw=c.norm2(z[:, 1:]), energy=energy,
                        seam=c.norm2(z[:, :, abs(c.coords(n)) >= n//2-4]),
                        active=c.norm2(z[0]), contact=sum(swap.local(r) for r in z))
        z[0] = swap.decode(z[0])
        row[key]["decoded"] = c.norm2(z[:, 1:])
        del start, z
    if not fault:
        checks["dark"] = np.sqrt(row["odd"]["decoded"])
    return dict(n=n, t=t, u=u, fault=fault, prep=prep, checks=checks, **row,
                flags=[k for k, x in checks.items() if x > 1e-9])
