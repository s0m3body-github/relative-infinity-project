"""Missing detections in the two observed three-site distributions.

Order xyzwabcd. Outcome indices 0,1,2 mean +1,-1,erasure. The comparison
model must explain *all* flags in each triple. Its unobserved BC coincidence
law is free. No independence of its losses is imposed.
"""
from functools import lru_cache, reduce
from itertools import product
import json

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

from . import bancal, scope


def probabilities(*values):
    if not all(0 <= v <= 1 for v in values):
        raise ValueError("outside the unit interval")


def tilt(b):
    """Optimal cos(2 theta) in the encoded family with loss only at B."""
    probabilities(b)
    return min(1., np.sqrt(2)*(1-b)/np.hypot(b, 1-b))


def source(u, visibility=1.):
    """B entangled with the two codewords on ACD. u = cos(2 theta)."""
    probabilities(u, visibility)
    z = np.diag([1., -1.])
    x = np.fliplr(np.eye(2))
    t = np.sqrt(1-u*u)
    dev = [(z, x), ((z+t*x)/np.hypot(1, t), (z-t*x)/np.hypot(1, t)), (z, x), (z, x)]
    psi = np.zeros(16)
    psi[[0, 3]] = np.sqrt(1+u)/2
    psi[[12, 15]] = np.sqrt(1-u)*np.array([1., -1.])/2
    q = np.empty((2,)*8)
    for k in bancal.bits(8):
        eff = [(np.eye(2)+(-1)**o*d[j])/2 for d, j, o in zip(dev, k[:4], k[4:])]
        q[k] = visibility*(psi @ reduce(np.kron, eff) @ psi)+(1-visibility)/16
    return q


def box():
    """No-signalling endpoint r=v=1. Its conditional game wins perfectly."""
    q = np.empty((2,)*8)
    for k in bancal.bits(8):
        x, y, z, w = k[:4]
        a, b, c, d = [(-1)**j for j in k[4:]]
        if x and w:
            q[k] = (1+b*c*(d if z else (-1)**y*a))/16
        else:
            left = a if not x else (-1)**y*a*d
            right = (a*d if w else d) if z == w else 0
            q[k] = (1+b*left)*(1+c*right)/16
    return q


def channel(e):
    return np.array([[e, 0], [0, e], [1-e, 1-e]])


def erased(q, rates):
    probabilities(*rates)
    return np.einsum("xyzwabcd,ia,jb,kc,ld->xyzwijkl", q,
                     *(channel(e) for e in rates), optimize=True)


def guess(q, rates):
    """Distribution of a local setting guess on one randomly chosen late side."""
    probabilities(*rates)
    a, b, c, d = rates
    if b+c > 1.5:
        raise ValueError("no such mixture")
    b0 = max(b, .5)
    c0 = 1.5-b0
    p = 2*(1-b0)
    return (p*erased(q, [a, .5*b/b0, c/c0, d])
            +(1-p)*erased(q, [a, b/b0, .5*c/c0, d]))


def score(p, missing=0):
    """Compute only the six measured terms. Zero is fair local replacement."""
    s = np.array([1., -1., missing])[:p.shape[-1]]
    total = 0.
    for (x, y, z, w), weight in zip(scope.WORDS, scope.lc_score()):
        if not weight:
            continue
        table = p[tuple(max(0, j-1) for j in (x, y, z, w))]
        values = [s if j else np.ones_like(s) for j in (x, y, z, w)]
        total += weight*np.einsum("abcd,a,b,c,d", table, *values)
    return float(total)


def observed(p):
    abd = p[:, :, 0].sum(axis=5)
    acd = p[:, 0].sum(axis=4)
    return np.r_[abd.ravel(), acd.ravel(), np.zeros(432)]


@lru_cache(maxsize=1)
def constraints():
    """Positive weights per x,w,a,d and deterministic ternary b0,b1,c0,c1.

    The first 432 equations impose ABD and ACD. The rest impose the
    equality of BCD across x and ABC across w, including missed clicks.
    """
    ii, jj, vv = [], [], []
    def entry(block, settings, outcomes, col, sign=1):
        a, b, c = outcomes
        x, y, z = settings
        ii.append(216*block+27*(4*x+2*y+z)+9*a+3*b+c)
        jj.append(col)
        vv.append(sign)

    keys = product(range(2), range(2), *([range(3)]*6))
    for j, (x, w, a, d, b0, b1, c0, c1) in enumerate(keys):
        for y, b in enumerate((b0, b1)):
            entry(0, (x, y, w), (a, b, d), j)
        for z, c in enumerate((c0, c1)):
            entry(1, (x, z, w), (a, c, d), j)
        for y, z in bancal.bits(2):
            b, c = (b0, b1)[y], (c0, c1)[z]
            entry(2, (y, z, w), (b, c, d), j, 1-2*x)
            entry(3, (x, y, z), (a, b, c), j, 1-2*w)
    return sparse.csc_matrix((vv, (ii, jj)), shape=(864, 2916))


def boundary(start, end):
    """Furthest point on the observed line admitting a silent completion."""
    rhs = observed(start)
    a = sparse.hstack((constraints(), (rhs-observed(end))[:, None]), format="csc")
    cost = np.zeros(a.shape[1])
    cost[-1] = -1
    r = linprog(cost, A_eq=a, b_eq=rhs, bounds=[(0, None)]*(len(cost)-1)+[(0, 1)],
                method="highs-ds", options={"primal_feasibility_tolerance": 1e-9,
                                           "dual_feasibility_tolerance": 1e-9})
    if not r.success:
        raise ArithmeticError(r.message)
    dual = r.eqlin.marginals
    slack = cost - a.T @ dual
    err = max(abs(a @ r.x-rhs).max(), -r.x.min(), r.x[-1]-1,
              -slack[:-1].min(), abs(r.fun-rhs @ dual-min(0., slack[-1])))
    if not np.isfinite(err) or err > 1e-7:
        raise ArithmeticError(err)
    return dict(limit=float(r.x[-1]), error=float(err))


def line(q, name, rates=(1., 1., 1., 1.)):
    """Vary visibility or the indicated late efficiencies. Each triple is affine."""
    if name == "visibility":
        start = erased(np.full_like(q, 1/16), rates)
    else:
        indices = {"late": (1, 2), "B": (1,), "C": (2,)}[name]
        if any(rates[i] != 1. for i in indices):
            raise ValueError("variable efficiencies should end at one")
        start = erased(q, [0 if i in indices else v for i, v in enumerate(rates)])
    return boundary(start, erased(q, rates))


LEVELS = (.75, .85, .90, .925, .95, .975, .99, 1.)
PARTS = ("box", "late", "B", "C", "uniform", "early", "tilted", "adverse")


def scan(part):
    records = []
    for v in LEVELS:
        q = source(0)
        if part in ("uniform", "early"):
            rates = [v]*4 if part == "uniform" else [v, 1, 1, v]
            row = line(q, "visibility", rates)
            score_full = score(erased(q, rates))
            row["fair"] = min(1., 6/score_full)
        elif part == "tilted":
            # Use eight fixed B transmission designs and solve for actual B efficiency.
            b = 2*v-1
            q = source(tilt(b))
            row = line(q, "B")
            row["design"] = b
            row["T"] = score(erased(q, [1, b, 1, 1]), 1)
        elif part == "adverse":
            q = bancal.born()
            row = line(q, "late", [v, 1, 1, v])
        else:
            a = box() if part == "box" else q
            noisy = v*a+(1-v)/16
            varied = "late" if part == "box" else part
            row = line(noisy, varied)
            lo = [1, int(varied == "C"), int(varied == "B"), 1]
            first, last = score(erased(noisy, lo)), score(noisy)
            row["fair"] = min(1., (6-first)/(last-first))
        records.append(dict(level=v, **row))
    return records


if __name__ == "__main__":
    for key in PARTS:
        print(json.dumps({key: scan(key)}))
