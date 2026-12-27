"""Unitary propagation in a fixed translation sector, with no cluster labels in the law."""
from math import acosh, ceil, exp, sinh
import numpy as np
from numba import njit
from scipy.special import jv
from scipy.sparse import diags, eye, kron
from scipy.sparse.linalg import expm_multiply


def coords(n):
    return (np.arange(n)+n//2) % n-n//2


def norm2(x):
    return float(np.vdot(x, x).real)


def packet(n, a, u, q, mode):
    # r,s are distances of the two outer launches from the middle one.
    d = coords(n)
    offset = a//2 if mode == "miss" else 0
    q = -q if mode == "away" else q
    def beam(x, k):
        z = d-x
        return np.exp(1j*k*d-(z/(a/4))**2)*(abs(z) <= a/3)
    f = np.outer(beam(-a-offset, q), beam(a-offset, -q))
    f = f+f.T
    i, j = np.ogrid[:n, :n]
    f = f+f[-i, j-i]+f[i-j, -j]
    if u > 0:
        f = f.conj()*(-1.)**(i+j)
    return np.ascontiguousarray(f/np.sqrt(norm2(f)))


def diagonal(n, u):
    diag = np.eye(n)*u
    diag[0] += u
    diag[:, 0] += u
    return diag


def H(f, v, parity):
    h = v*f
    for step in (1, -1):
        h -= np.roll(f, step, axis=0)+np.roll(f, step, axis=1)
        h -= parity*np.roll(f, (step, step), axis=(0, 1))
    return h


@njit
def recurrence(prev, now, v, parity, center, scale, coeff, result):
    # Reuse the old buffer. Only its centre is read in each stencil.
    n = len(now)
    for k in range(2, len(coeff)):
        for i in range(n):
            ip = 0 if i+1 == n else i+1
            im = n-1 if i == 0 else i-1
            for j in range(n):
                jp = 0 if j+1 == n else j+1
                jm = n-1 if j == 0 else j-1
                t = (v[i, j]-center)*now[i, j]-now[ip, j]-now[im, j]-now[i, jp]-now[i, jm]
                t -= parity*(now[im, jm]+now[ip, jp])
                prev[i, j] = (2./scale)*t-prev[i, j]
        for col in range(coeff.shape[1]):
            z = coeff[k, col]
            if z != 0:
                for i in range(n):
                    for j in range(n):
                        result[col, i, j] += z*prev[i, j]
        prev, now = now, prev


def propagate(f, u, parity, times):
    v = diagonal(len(f), u)
    center, scale = 1.5*u, 6+1.5*abs(u)
    times = np.asarray(times)
    x = float(max(abs(times))*scale)
    degree = ceil(1.15*x+45+3*x**(1/3))
    order = np.arange(degree+1)[:, None]
    coeff = 2.*(-1j)**(order % 4)*jv(order, scale*times)*np.exp(-1j*center*times)
    coeff[0] /= 2
    first = (H(f, v, parity)-center*f)/scale
    result = coeff[0, :, None, None]*f+coeff[1, :, None, None]*first
    recurrence(f.copy(), first, v, parity, center, scale, coeff, result)
    alpha = acosh((degree+1)/x)
    bound = 2*exp(x*sinh(alpha)-(degree+1)*alpha)/(1-exp(-alpha))
    return result, dict(degree=degree, tail=bound)


def orbitals(n, u):
    # A two-body eigenstate in d=x1-x2 at pair momentum K, phase anchored to x2.
    if u == 0:
        raise ValueError("no bound branch")
    k = 2*np.pi*np.fft.fftfreq(n)
    d = coords(n)[:, None]
    z = 4*np.cos(k/2)
    root = np.hypot(u, z)
    ratio = -np.sign(u)*z/(root+abs(u))
    phi = ratio**abs(d)*np.exp(.5j*d*k)*np.sqrt(abs(u)/root)
    tail = float(np.max(abs(ratio)**(n//2))*np.sqrt(2))
    phi /= np.linalg.norm(phi, axis=0)
    return phi, np.sign(u)*root, tail


def two(n, a, u, q):
    # Fixed pair momentum zero. The initial separation is twice a.
    d = coords(n)
    x = d+2*a
    wave = np.exp(1j*d*q-(x/(a/3))**2)*(abs(x) <= a/2)
    wave += wave[-np.arange(n)]
    if u > 0:
        wave = wave.conj()*(-1.)**d
    wave /= np.linalg.norm(wave)
    h = diags([-2., -2., -2., -2.], [-1, 1, n-1, 1-n], shape=(n, n)).tolil()
    h[0, 0] = u
    out = expm_multiply(-1j*h.tocsr(), wave, start=0, stop=2*a/(2*np.sin(q)), num=9)
    phi = orbitals(n, u)[0][:, 0] if u else np.zeros(n)
    weights = abs(out@phi.conj())**2
    return dict(initial=weights[0], final=weights[-1], peak=max(abs(out[:, 0])**2),
                contact=(abs(out[:, 0])**2).tolist(), drift=max(abs(weights-weights[0])))


def full_check(n, u):
    # Independent labelled coordinate Hamiltonian, with the symmetric launch embedded.
    parity = -1 if u > 0 else 1
    x, y, z = np.ogrid[:n, :n, :n]
    f = packet(n, 2, u, np.pi/3, "hit")
    def lift(g):
        return g[x-z, y-z]*parity**z/np.sqrt(n)
    a = diags([-1.]*4, [-1, 1, n-1, 1-n], shape=(n, n))
    h = kron(a, eye(n*n))+kron(eye(n), kron(a, eye(n)))+kron(eye(n*n), a)
    h += diags((u*(x == y)+u*(y == z)+u*(z == x)).ravel())
    got = propagate(f, u, parity, [1.73])[0][0]
    ref = expm_multiply(-1.73j*h.tocsr(), lift(f).ravel())
    return float(np.linalg.norm(lift(got).ravel()-ref))


def channel(f, modes, parity, cutoff):
    # Transform y=x2-x3 at fixed d=x1-x2. Each possible spectator is equivalent.
    n = len(f)
    i, j = np.ogrid[:n, :n]
    d = coords(n)
    k = 2*np.pi*np.fft.fftfreq(n)
    phi, energy, _ = modes
    mixed = np.fft.fft(f[(i+j) % n, j], axis=1, norm="ortho")
    amp = (phi.conj()*mixed).sum(axis=0)
    prob = abs(amp)**2
    projected = phi*amp
    def back(g):
        return np.fft.ifft(g, axis=1, norm="ortho")[i-j, j]
    p = back(projected)
    w = abs(p)**2
    mass = float(prob.sum())
    rel_v = (-4/energy+2*parity)*np.sin(k)
    flux = (p.conj()*back(projected*rel_v)).real*np.sign(d)
    image = parity**i*p[-i, j-i]
    cut = (abs(d[:, None]) >= cutoff) & (abs(d) >= cutoff)
    # A hard separation plus finite pair diameter makes the three sectors disjoint.
    compact = cut & (abs(d[i-j]) < cutoff)
    overlap = float(np.vdot(p, image).real)
    return dict(projected=3*mass, separated=3*w[compact].sum(),
                outer=3*w[cut].sum(), overlap=6*overlap, outward=3*flux[compact].sum(),
                channel_energy=3*(prob@(energy-2*parity*np.cos(k))),
                third_energy=3*(prob@(-2*parity*np.cos(k))),
                mean_distance=3*(w*abs(d)).sum(), far_contact=3*w[cut & (i == j)].sum())


def read(f, u, parity, modes, cutoff):
    n = len(f)
    i, j = np.ogrid[:n, :n]
    d = coords(n)
    h = H(f, diagonal(n, u), parity)
    energy = float(np.vdot(f, h).real)
    actual = abs(f.diagonal())**2
    row = dict(norm=norm2(f), energy=energy, spread=np.sqrt(norm2(h-energy*f)),
               contact=3*float(actual.sum()), triple=float(actual[0]),
               remote_contact=3*float(actual[abs(d) >= cutoff].sum()),
               seam=float((abs(f[abs(d) >= n//2-4])**2).sum()),
               exchange=np.sqrt(norm2(f-parity**i*f[-i, j-i])+norm2(f-f.T)))
    if modes is not None:
        row.update(channel(f, modes, parity, cutoff))
    return row


def run(n, a, u, divisor, mode, reverse=False):
    q = np.pi/divisor
    parity = -1 if u > 0 else 1
    cutoff = max(4, a//3)
    f = packet(n, a, u, q, mode)
    modes = orbitals(n, u) if u else None
    times = a/(2*np.sin(q))*np.array([1., 1.5, 2., 2.5])
    out, scale = propagate(f, u, parity, times)
    rows = [read(z, u, parity, modes, cutoff) for z in [f, *out]]
    flags = []
    drift = max(max(abs(t[m]-rows[0][m]) for t in rows) for m in ("energy", "spread"))
    invariant = max(max(abs(t["norm"]-1), t["exchange"]) for t in rows)
    checks = dict(drift=drift, invariant=invariant, **scale)
    if invariant > 2e-10 or drift > 2e-10 or scale["tail"] > 1e-12:
        flags.append("invariants")
    if reverse:
        back = propagate(out[-1], u, parity, [-times[-1]])[0][0]
        checks["reverse"] = np.sqrt(norm2(back-f))
        if checks["reverse"] > 2e-10:
            flags.append("reverse")
    return dict(n=n, a=a, u=u, divisor=divisor, mode=mode, times=times.tolist(),
                threshold=4*(1+np.cos(q)), cut=cutoff, flags=flags, checks=checks,
                orbital_tail=modes[2] if modes else None, trace=rows)
