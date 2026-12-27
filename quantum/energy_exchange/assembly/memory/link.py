"""An occupation-dependent spin swap elementary on one pair of particles."""
import json
from pathlib import Path
import numpy as np
from numba import njit
from scipy.sparse import coo_matrix, diags, eye, kron, lil_matrix
from scipy.sparse.linalg import expm_multiply
from .. import collision as c
from .. import node as b
from .. import phase as p
from .. import walk
from . import write as w


def edges(kind):
    links = []
    if kind in ("triple", "both"):
        links.extend([(-1, -1, 0, 0), (0, 0, 1, 1)])
    if kind in ("cross", "both"):
        links.extend([(-1, 0, 0, 1), (0, -1, 1, 0)])
    if kind not in ("both", "cross", "triple", "full"):
        raise ValueError(kind)
    return np.array(links, dtype=np.int64).reshape(-1, 4)


def H(a, v, links):
    out = c.H(a, v, 1)
    for i, j, x, y in links:
        out[i, j] += 4*a[x, y]
        out[x, y] += 4*a[i, j]
    return out


@njit
def recurrence(prev, now, v, links, mid, step, coeff, result):
    n = len(now)
    for order in range(2, len(coeff)):
        for i in range(n):
            im, ip = (n-1 if i == 0 else i-1), (0 if i+1 == n else i+1)
            for j in range(n):
                jm, jp = (n-1 if j == 0 else j-1), (0 if j+1 == n else j+1)
                x = (v[i, j]-mid)*now[i, j]-now[im, j]-now[ip, j]-now[i, jm]-now[i, jp]
                prev[i, j] = step*(x-now[im, jm]-now[ip, jp])-prev[i, j]
        for i, j, x, y in links:
            prev[i, j] += step*4*now[x, y]
            prev[x, y] += step*4*now[i, j]
        for col in range(coeff.shape[1]):
            z = coeff[order, col]
            if z != 0:
                for i in range(n):
                    for j in range(n):
                        result[col, i, j] += z*prev[i, j]
        prev, now = now, prev


def propagate(a, kind, times):
    if kind == "full":
        return w.shifted(a, 0., times)
    v = b.potential(len(a), "plain")
    links = edges(kind)
    mid, scale, coeff, tail = w.expansion(-16., 6., times)
    first = (H(a, v, links)-mid*a)/scale
    out = coeff[0, :, None, None]*a+coeff[1, :, None, None]*first
    recurrence(a.copy(), first, v, links, mid, 2/scale, coeff, out)
    return out, tail


def direct_check(n, kind):
    # Three labelled coordinates and the physical carrier spin, without changing basis.
    dim = n**3
    h = lil_matrix((2*dim, 2*dim))
    def loc(x, spin):
        return ((spin*n+x[0])*n+x[1])*n+x[2]

    def count(x):
        return np.array([x[0] == x[2], x[1] == x[2]])
    for j in range(2*dim):
        x = list(np.unravel_index(j % dim, (n, n, n)))
        occ = count(x)
        spin = j//dim
        h[j, j] = -2*(int(occ.sum())+int(x[0] == x[1]))
        for slot in range(3):
            for d in (-1, 1):
                y = x.copy()
                y[slot] = (y[slot]+d) % n
                changed = np.count_nonzero(count(y) != occ)
                link = "cross" if occ.sum() == 1 else "triple"
                if changed == 2 and kind in ("both", link):
                    # -I + 2(I-X)
                    h[j, loc(y, spin)] += 1
                    h[j, loc(y, 1-spin)] -= 2
                else:
                    h[j, loc(y, spin ^ (changed % 2))] -= 1
    a = np.exp(1j*np.arange(n*n)**2).reshape(n, n)/n
    x, y, z = np.ogrid[:n, :n, :n]
    flip = (x == z) ^ (y == z)
    def lift(f, g):
        lo, hi = f[x-z, y-z], g[x-z, y-z]
        return np.stack((np.where(flip, hi, lo), np.where(flip, lo, hi)))/np.sqrt(n)
    inp = lift(a, np.zeros_like(a))
    ref = expm_multiply(-1.7j*h.tocsr(), inp.ravel())
    u = c.propagate(a, -2., 1, [1.7])[0][0]
    v = propagate(a, kind, [1.7])[0][0]
    return float(np.linalg.norm(lift((u+v)/2, (u-v)/2).ravel()-ref))


def spin(u, v):
    # The X populations are both 1/2. Store the complete remaining coherence.
    z = np.vdot(u, v)
    return dict(real=float(z.real), imag=float(z.imag), flip=c.norm2(u-v)/4,
                purity=float((1+abs(z)**2)/2))


def counts(g):
    return float(c.norm2(g.diagonal())+c.norm2(g[0])+c.norm2(g[:, 0]))


def pair(g, modes):
    # Two indistinguishable visitors. The carrier is distinguishable.
    i, j = np.ogrid[:len(g), :len(g)]
    vv = c.channel(g, modes, 1, 16)["separated"]/3
    mv = c.channel(g[i-j, -j], modes, 1, 16)["separated"]/3
    return dict(visitors=vv, carrier=2*mv, total=vv+2*mv)


def trial(n, t, theta, kind, reverse=False):
    a, prep = b.clean(n, theta, t)
    times = [1.5*t, 2*t]
    plain, tail = w.shifted(a, 0., times)
    changed, e = propagate(a, kind, times) if kind != "full" else (plain, tail)
    checks = dict(invariant=0., fringe=0., exchange=0., tail=max(e, tail))
    if reverse:
        back = propagate(changed[-1], kind, [-2*t])[0][0]
        checks["reverse"] = np.sqrt(c.norm2(back-a))
    v = b.potential(n, "plain")
    links = edges(kind)
    modes = c.orbitals(n, -2)
    d = np.ones(n)
    d[0] = -1
    sign = d[:, None]*d
    data = {}
    for key, s in (("even", 1), ("odd", -1)):
        trace = []
        z = (a+s*p.reflect(a))/np.sqrt(2)
        en = float(np.vdot(z, H(z, v, links)).real)
        for x, y in zip(plain, changed, strict=True):
            u, g = ((z+s*p.reflect(z))/np.sqrt(2) for z in (x, y))
            checks["invariant"] = max(checks["invariant"], abs(1-c.norm2(g)), abs(1-c.norm2(u)),
                                      abs(np.vdot(g, H(g, v, links)).real-en))
            checks["exchange"] = max(checks["exchange"], np.linalg.norm(g-g.T))
            trace.append(dict(decoded=spin(u, g), raw=spin(u, sign*g), plain_count=counts(u),
                              minus_count=counts(g), energy=en))
        trace[-1].update(plain=pair(u, modes), minus=pair(g, modes))
        data[key] = trace
    for j, (x, y) in enumerate(zip(plain, changed, strict=True)):
        mix = .5*(data["even"][j]["decoded"]["flip"]+data["odd"][j]["decoded"]["flip"])
        checks["fringe"] = max(checks["fringe"], abs(spin(x, y)["flip"]-mix))
    return dict(n=n, t=t, theta=theta, kind=kind, prep=prep, checks=checks, **data,
                flags=[k for k, v in checks.items() if v > 1e-9])


def two_h(n, j, u, slope):
    x = np.arange(n)-n//2
    hop = diags([-j, slope*x, -j], [-1, 0, 1], shape=(n, n))
    base = (kron(hop, eye(n))+kron(eye(n), hop)+diags(u*np.eye(n).ravel())).tocoo()
    base.sum_duplicates()
    contact = np.eye(n, dtype=bool).ravel()
    changes = contact[base.col] ^ contact[base.row]
    dim = n*n
    r, s = base.row, base.col
    full = coo_matrix((np.tile(base.data, 2), (np.r_[r, r+dim], np.r_[s+changes*dim, s+(~changes)*dim])),
                      shape=(2*dim, 2*dim))
    return base.tocsr(), full.tocsr(), contact


def walk_test(i):
    # The recorded same-site positional data stay fixed. No fitting.
    data = json.loads(Path(walk.__file__).with_name("walks.json").read_text())["results"]
    t = walk.SETTINGS[i-1][-1]
    errors, flips = [], []
    for key in ("main", "free", "fit", *(["gradient"] if i == 4 else [])):
        for row in data[f"{i}-{key}"]["cases"]:
            _, m, _ = two_h(23, row["j"], row["u"], row["gradient"])
            a = np.zeros(2*23**2)
            a[23**2//2] = 1.
            z = expm_multiply(-2j*np.pi*t*.001*m, a).reshape(2, 23, 23)
            errors.append(abs(2*(abs(z)**2).sum(axis=0)-np.array(row["gamma"])).max())
            flips.append([key, row["gradient"], c.norm2(z[1]), 1-row["double"]])
    error = max(errors+[abs(a-b1) for _, _, a, b1 in flips])
    return dict(error=error, flips=flips, flags=["position"] if error > 2e-10 else [])


def probes():
    n = 7
    base, full, tag = two_h(n, 1., -2., 0.)
    d = n*n
    a = np.zeros(d, complex)
    a[2*n+4] = 1
    x = expm_multiply(-1.2j*base, a)
    y = expm_multiply(-1.2j*full, np.r_[a, a*0])
    # Joint probabilities at both times, keeping the whole spin within each path.
    mids = np.eye(d)*x
    record = np.vstack([np.eye(d)*b1 for b1 in y.reshape(2, d)])
    first = abs(expm_multiply(-.7j*base, mids))**2
    other = abs(expm_multiply(-.7j*full, record).reshape(2, d, d))**2
    spin_read = c.norm2(y[d:])
    a[:] = 0
    a[d//2] = 1/np.sqrt(2)
    a[d//2+1] = 1j/np.sqrt(2)
    target = abs(expm_multiply(-.61j*base, a))**2
    def difference(z):
        out = expm_multiply(-.61j*full, z)
        return float(abs((abs(out.reshape(2, d))**2).sum(axis=0)-target).sum()/2)
    return dict(history=abs(first-other.sum(axis=0)).max(), spin=spin_read,
                coherent=difference(np.r_[a, a*0]), restored=difference(np.r_[a*(~tag), a*tag]), flags=[])
