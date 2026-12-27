"""A visitor entering or exiting the carrier site exchanges spins with it."""
from itertools import permutations
import numpy as np
from numba import njit
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import expm_multiply
from .. import collision as c
from .. import phase as p
from . import write as w


def launch(n, t, theta, width, motion, offset):
    # The carrier may be pinned, so its free phase must be treated separately.
    ids = np.arange(n)
    k = 2*np.pi*np.fft.fftfreq(n)
    ok = ((4*ids//n) % 2 == 1) & (4*ids % n != 0)
    if n % 4 or np.any(ok & ok[-ids]):
        raise ValueError("use disjoint quadrants")
    third = (-ids[:, None]-ids) % n
    def beam(center):
        dist = (k-center+np.pi) % (2*np.pi)-np.pi
        return ok*np.sin(2*k)**2*np.exp(-.25*(dist/width)**2)
    beams = [beam(z) for z in (np.pi/2+theta/2, -np.pi/2+theta/2, -theta)]
    f = sum(a[:, None]*b*d[third] for a, b, d in permutations(beams))
    e = -2*np.cos(k)
    F = f*np.exp(1j*t*(e[:, None]+e+motion*e[third])-1j*offset*k[third])
    F /= np.linalg.norm(F)
    # Among symmetric matrices on the allowed supports, set every row sum to zero.
    support = ok[:, None] & ok & ok[third]
    gram = np.diag(support.sum(axis=1))+support
    val, vec = np.linalg.eigh(gram.astype(float))
    keep = val > val[-1]*1e-12
    W = vec[:, keep]/np.sqrt(val[keep])
    lam = W@(W.T@F.sum(axis=1))
    G = F-support*(lam[:, None]+lam)
    G /= np.linalg.norm(G)
    a = np.fft.ifft2(G, norm="ortho")
    return np.ascontiguousarray(a), dict(change=np.linalg.norm(G-F),
                                        prior_contact=2*c.norm2(F.sum(axis=1))/n,
                                        removed_contact=c.norm2(a[0])+c.norm2(a[:, 0]),
                                        forbidden=c.norm2(G[~support]))


def decode(a):
    # Index of the minority spin is 0 for M, 1 or 2 for the corresponding visitor.
    z = a.copy()
    z[[0, 1], 0, 1:] = a[[1, 0], 0, 1:]
    z[[0, 2], 1:, 0] = a[[2, 0], 1:, 0]
    return z


def H(z, v, motion):
    y = np.stack([c.H(a, v, motion) for a in z])
    for step in (1, -1):
        for i, j in ((0, step), (step, 0)):
            y[0, i] += z[0, j]-z[1, j]
            y[1, i] += z[1, j]-z[0, j]
            y[0, :, i] += z[0, :, j]-z[2, :, j]
            y[2, :, i] += z[2, :, j]-z[0, :, j]
    return y


@njit
def recurrence(prev, now, v, motion, mid, step, coeff, result):
    n = len(v)
    for order in range(2, len(coeff)):
        for spin in range(3):
            a, f = now[spin], prev[spin]
            for i in range(n):
                im, ip = (n-1 if i == 0 else i-1), (0 if i+1 == n else i+1)
                for j in range(n):
                    jm, jp = (n-1 if j == 0 else j-1), (0 if j+1 == n else j+1)
                    x = (v[i, j]-mid)*a[i, j]-a[im, j]-a[ip, j]-a[i, jm]-a[i, jp]
                    if motion:
                        x -= motion*(a[im, jm]+a[ip, jp])
                    f[i, j] = step*x-f[i, j]
        for j in (-1, 1):
            for i, y in ((0, j), (j, 0)):
                for l in range(n):
                    a = step*(now[0, y, l]-now[1, y, l])
                    prev[0, i, l] += a
                    prev[1, i, l] -= a
                    b = step*(now[0, l, y]-now[2, l, y])
                    prev[0, l, i] += b
                    prev[2, l, i] -= b
        for col in range(coeff.shape[1]):
            z = coeff[order, col]
            if z != 0:
                for s in range(3):
                    for i in range(n):
                        for j in range(n):
                            result[col, s, i, j] += z*prev[s, i, j]
        prev, now = now, prev


def propagate(state, u, motion, times):
    v = c.diagonal(state.shape[1], u)
    width = 4+2*abs(motion)
    mid, scale, coeff, tail = w.expansion(v.min()-width, v.max()+width, times)
    first = (H(state, v, motion)-mid*state)/scale
    result = coeff[0, :, None, None, None]*state+coeff[1, :, None, None, None]*first
    recurrence(state.copy(), first, v, motion, mid, 2/scale, coeff, result)
    return result, tail


def single(n, u):
    m = lil_matrix((2*n, 2*n))
    for j in range(n):
        for spin in range(2):
            r = spin*n+j
            m[r, r] = u*(j == 0)
            for d in (-1, 1):
                y = (j+d) % n
                x = spin ^ int((y == 0) != (j == 0))
                m[r, n*x+y] = -1
    a = np.zeros(2*n)
    a[2] = 1.
    z = expm_multiply(-2j*m.tocsr(), a).reshape(2, n)
    z[:, 0] = z[::-1, 0].copy()
    return float(np.linalg.norm(z[1]))


def explicit(n, u, motion):
    # Separate physical coordinates and real swaps, including the moving carrier control.
    dim = n**3
    h = lil_matrix((3*dim, 3*dim))
    for j in range(3*dim):
        x = list(np.unravel_index(j % dim, (n, n, n)))
        spin = j//dim
        h[j, j] = u*sum(int(x[a] == x[d]) for a in range(3) for d in range(a+1, 3))
        for slot in (0, 1, 2):
            for step in (1, -1):
                y = x.copy()
                y[slot] = (y[slot]+step) % n
                z = spin
                if slot and (x[slot] == x[0] or y[slot] == y[0]) and spin in (0, slot):
                    z = slot-spin
                h[j, ((z*n+y[0])*n+y[1])*n+y[2]] -= motion if not slot else 1
    a = np.exp(1j*np.arange(3*n*n)**2).reshape(3, n, n)/(np.sqrt(3)*n)
    r, x, y = np.ogrid[:n, :n, :n]
    def lift(z):
        return z[:, x-r, y-r]/np.sqrt(n)
    ref = expm_multiply(-1.72j*h.tocsr(), lift(a).ravel())
    out = propagate(a, u, motion, [1.72])[0][0]
    return float(np.linalg.norm(ref-lift(out).ravel()))


def control(z, u, time):
    # Full conjugation, also on the four links at the triple, has no residual.
    state = np.zeros((3, *z.shape), complex)
    state[0] = z
    start = decode(state)
    v = c.diagonal(len(z), u)
    n = len(z)
    m = lil_matrix((state.size, state.size))
    def loc(i, j, s):
        if i == 0 and j != 0 and s in (0, 1):
            s = 1-s
        elif j == 0 and i != 0 and s in (0, 2):
            s = 2-s
        return (s*n+i)*n+j
    for i in range(n):
        for j in range(n):
            for spin in range(3):
                r = loc(i, j, spin)
                m[r, r] = v[i, j]
                for d in (-1, 1):
                    m[r, loc((i+d) % n, j, spin)] -= 1
                    m[r, loc(i, (j+d) % n, spin)] -= 1
    raw = expm_multiply(-1j*time*m.tocsr(), start.ravel()).reshape(state.shape)
    return float(np.linalg.norm(decode(raw)[1:]))


def reflect(z):
    return np.stack([p.reflect(a) for a in z])


def local(z):
    return c.norm2(z[:, 0])+c.norm2(z[:, :, 0])


def trial(n, t, theta, width, u, motion=0., offset=0, reverse=False):
    a, prep = launch(n, t, theta, width, motion, offset)
    init = np.zeros((3, n, n), complex)
    init[0] = a
    waves, tail = propagate(init, u, motion, [1.5*t, 2*t])
    v = c.diagonal(n, u)
    report = {}
    checks = dict(tail=tail, invariant=0., exchange=0., dark=0., fringe=0.,
                  support=np.sqrt(prep["removed_contact"]+prep["forbidden"]))
    if reverse:
        back = propagate(waves[-1], u, motion, [-2*t])[0][0]
        checks["reverse"] = np.sqrt(c.norm2(back-init))
    for label, sign in (("even", 1), ("odd", -1)):
        origin = (init+sign*reflect(init))/np.sqrt(2)
        energy = np.vdot(origin, H(origin, v, motion)).real
        trace = []
        for f in waves:
            z = (f+sign*reflect(f))/np.sqrt(2)
            en = np.vdot(z, H(z, v, motion)).real
            checks["invariant"] = max(checks["invariant"], abs(1-c.norm2(z)), abs(en-energy))
            checks["exchange"] = max(checks["exchange"], np.linalg.norm(z[0]-z[0].T),
                                    np.linalg.norm(z[1]-z[2].T))
            # The fully symmetric spin component propagates with no spin-dependent factors.
            aligned = z.sum(axis=0)
            checks["invariant"] = max(checks["invariant"], abs(1-c.norm2(aligned)))
            row = dict(raw=c.norm2(z[1:]), decoded=c.norm2(decode(z)[1:]), energy=en,
                       contact=local(z), aligned_contact=local(aligned[None]),
                       visitor_pair=c.norm2(z.diagonal(axis1=1, axis2=2)),
                       aligned_pair=c.norm2(aligned.diagonal()), triple=c.norm2(z[:, 0, 0]),
                       seam=c.norm2(z[:, abs(c.coords(n)) >= n//2-4]))
            if label == "odd" and motion == 0.:
                checks["dark"] = max(checks["dark"], np.sqrt(row["decoded"]))
            trace.append(row)
        report[label] = trace
    for j, f in enumerate(waves):
        held = decode((f+np.exp(.71j)*reflect(f))/np.sqrt(2))
        pred = report["even"][j]["decoded"]*np.cos(.355)**2+report["odd"][j]["decoded"]*np.sin(.355)**2
        checks["fringe"] = max(checks["fringe"], abs(c.norm2(held[1:])-pred))
    return dict(n=n, t=t, theta=theta, width=width, u=u, motion=motion, offset=offset,
                prep=prep, checks=checks, **report, flags=[k for k, val in checks.items() if val > 1e-9])
