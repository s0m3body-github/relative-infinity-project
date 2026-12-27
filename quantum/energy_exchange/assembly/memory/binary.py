"""An explicit intermediate level. The generator is a sum of one- and two-body terms."""
import numpy as np
from numba import njit
from scipy.sparse import bmat, diags, lil_matrix
from scipy.sparse.linalg import expm_multiply
from .. import collision as c
from .. import node as b
from .. import phase as p
from . import write as w


def fields(n, h, gap, shift, sign):
    v = c.diagonal(n, -2.)
    a = (np.arange(n) == 0)*1.
    low = v+shift*(h/2)*(a[:, None]+a)
    transition = np.sqrt(gap*h/2)*(a[:, None]+sign*a)
    return low, v+gap, transition


def H(z, terms):
    lo, hi, k = terms
    return np.stack((c.H(z[0], lo, 1)+k*z[1], c.H(z[1], hi, 1)+k*z[0]))


@njit
def recurrence(prev, now, lo, hi, coupling, mid, step, coeff, result):
    n = len(lo)
    for order in range(2, len(coeff)):
        for spin in (0, 1):
            diag = lo if spin == 0 else hi
            a, d, f = now[spin], now[1-spin], prev[spin]
            for i in range(n):
                im, ip = (n-1 if i == 0 else i-1), (0 if i+1 == n else i+1)
                for j in range(n):
                    jm, jp = (n-1 if j == 0 else j-1), (0 if j+1 == n else j+1)
                    x = (diag[i, j]-mid)*a[i, j]+coupling[i, j]*d[i, j]
                    x -= a[im, j]+a[ip, j]+a[i, jm]+a[i, jp]+a[im, jm]+a[ip, jp]
                    f[i, j] = step*x-f[i, j]
        for col in range(coeff.shape[1]):
            z = coeff[order, col]
            if z != 0:
                for s in (0, 1):
                    for i in range(n):
                        for j in range(n):
                            result[col, s, i, j] += z*prev[s, i, j]
        prev, now = now, prev


def move(x, y, terms, times):
    lo, hi, k = terms
    centre, radius = (lo+hi)*.5, np.hypot((lo-hi)*.5, k)
    mid, scale, coeff, tail = w.expansion((centre-radius).min()-6, (centre+radius).max()+6, times)
    z = np.stack((x, y))
    first = (H(z, terms)-mid*z)/scale
    result = coeff[0, :, None, None, None]*z+coeff[1, :, None, None, None]*first
    recurrence(z, first, *terms, mid, 2/scale, coeff, result)
    return result, tail


def channels(z, h, gap, shift, times, reverse=False):
    branches, checks = [], dict(tail=0., reverse=0.)
    for sign in (1, -1):
        v = fields(len(z), h, gap, shift, sign)
        waves, error = move(z, np.zeros_like(z), v, times)
        if reverse:
            back = move(*waves[-1], v, [-times[-1]])[0][0]
            checks["reverse"] = max(checks["reverse"], np.sqrt(c.norm2(back[0]-z)+c.norm2(back[1])))
        checks["tail"] = max(checks["tail"], error)
        branches.append(waves)
    a, d = branches
    # Orders 000, 111, e10, e01. The carrier is the first internal symbol.
    return np.stack(((a[:, 0]+d[:, 0])/2, (a[:, 0]-d[:, 0])/2,
                     (a[:, 1]+d[:, 1])/2, (a[:, 1]-d[:, 1])/2), axis=1), checks


def check_full(n, gap, shift):
    # Independent generator in physical spin configurations, prior to block reduction.
    dim = n*n
    m = lil_matrix((4*dim, 4*dim))
    for r in range(n):
        for s in range(n):
            pos = n*r+s
            for spin in range(4):
                j = spin*dim+pos
                value = -2*((r == 0)+(s == 0)+(r == s))
                m[j, j] = value+(gap if spin >= 2 else shift*((r == 0)+(s == 0)))
                for a, d in ((1, 0), (0, 1), (1, 1)):
                    for t in (1, -1):
                        m[j, spin*dim+((r+a*t) % n)*n+(s+d*t) % n] = -1
            for a, d, condition in ((0, 2, r), (0, 3, s), (1, 2, s), (1, 3, r)):
                if not condition:
                    i, j = a*dim+pos, d*dim+pos
                    m[i, j] = m[j, i] = np.sqrt(gap)
    z = np.exp(1j*np.arange(dim)**2).reshape(n, n)/n
    x = np.zeros(4*dim, complex)
    x[:dim] = z.ravel()
    expected = expm_multiply(-1.3j*m.tocsr(), x)
    actual = channels(z, 2., gap, shift, [1.3])[0][0]
    return float(np.linalg.norm(expected-actual.ravel()))


def isolated(gap, shift):
    # One visitor. The excited level is the only accessible alternative.
    n = 192
    kin = diags([-2.]*4, [-1, 1, n-1, 1-n], shape=(n, n))
    q = diags((np.arange(n) == 0)*1.)
    a = kin-2*q
    g = np.sqrt(gap)*q
    h = bmat([[a+shift*q, g], [g, a+diags(np.full(n, float(gap)))]], format="csr")
    r = c.coords(n)
    z = np.exp(-1j*np.pi*r/2-((r-32)/6)**2)
    z /= np.linalg.norm(z)
    init = np.r_[z, np.zeros_like(z)]
    ref = expm_multiply(-16j*a.tocsr(), z)
    out = expm_multiply(-16j*h, init)
    return dict(excited=c.norm2(out[n:]), full_error=np.linalg.norm(out-np.r_[ref, np.zeros_like(ref)]),
                fidelity=abs(np.vdot(ref, out[:n]))**2,
                drift=max(abs(1-c.norm2(out)), abs(np.vdot(out, h@out)-np.vdot(init, h@init))))


def reflect(y):
    return np.stack([p.reflect(a) for a in y])


def energy(x, plus, minus):
    a, d, y, z = x
    ans = 0.
    for sign, v in ((1, plus), (-1, minus)):
        arr = np.stack((a+sign*d, y+sign*z))
        ans += .5*np.vdot(arr, H(arr, v)).real
    return float(ans)


def trial(n, t, theta, gap, shift, reverse=False):
    z, prep = b.clean(n, theta, t)
    times = [t, 2*t]
    waves, checks = channels(z, 2., gap, shift, times, reverse)
    direct, _ = w.evolve(z, 2., [2*t])
    terms = [fields(n, 2., gap, shift, s) for s in (1, -1)]
    checks.update(invariant=0., exchange=0., fringe=0.)
    rows = {}
    for key, sign in (("even", 1), ("odd", -1)):
        origin = (z+sign*p.reflect(z))/np.sqrt(2)
        start = np.zeros_like(waves[0])
        start[0] = origin
        e0 = energy(start, *terms)
        trace = []
        for u in waves:
            v = (u+sign*reflect(u))/np.sqrt(2)
            en = energy(v, *terms)
            checks["invariant"] = max(checks["invariant"], abs(1-c.norm2(v)), abs(en-e0))
            checks["exchange"] = max(checks["exchange"], np.linalg.norm(v[0]-v[0].T),
                                    np.linalg.norm(v[1]-v[1].T), np.linalg.norm(v[2]-v[3].T))
            trace.append(dict(mark=c.norm2(v[1]), intermediate=c.norm2(v[2:]), energy=en,
                              close=c.norm2(v[:, 0, :])+c.norm2(v[:, :, 0])))
        ref = np.stack([(a[0]+sign*p.reflect(a[0]))/np.sqrt(2) for a in direct])
        trace[-1].update(target=c.norm2(ref[1]), low_error=np.linalg.norm(v[:2]-ref),
                         error=abs(trace[-1]["mark"]-c.norm2(ref[1])),
                         full_error=np.sqrt(c.norm2(v[:2]-ref)+c.norm2(v[2:])))
        rows[key] = trace
    for j, u in enumerate(waves):
        held = c.norm2((u[1]+np.exp(.71j)*p.reflect(u[1]))/np.sqrt(2))
        predicted = rows["even"][j]["mark"]*np.cos(.355)**2+rows["odd"][j]["mark"]*np.sin(.355)**2
        checks["fringe"] = max(checks["fringe"], abs(held-predicted))
    return dict(n=n, t=t, theta=theta, gap=gap, compensated=shift, prep=prep, trace=rows,
                checks=checks, flags=[k for k, v in checks.items() if v > 1e-8])
