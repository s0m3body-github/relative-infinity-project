"""A sharp cluster bound with a third, recorded erasure outcome per site."""
from functools import lru_cache
from itertools import product
import json

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

from . import bancal, loss, scope

SIGNS = np.array([1., -1., 0.])
LABEL = {1: 0, -1: 1, 0: 2}


def floor(v, rates):
    loss.probabilities(v, *rates)
    a, b, c, d = rates
    return max(0., (a*d*(v*(b/np.sqrt(2)+c)-1.5)
                    -min(b, c)*(a*(1-d)+d*(1-a)))/2)


def witness(p, penalty):
    """Lower bound from observed ABD and ACD. Choose the penalty side beforehand."""
    if penalty not in ("B", "C"):
        raise ValueError(penalty)
    a, s, d = np.meshgrid(SIGNS, SIGNS, SIGNS, indexing="ij")
    good = abs(a*d)
    total = 0.
    for y, z in bancal.bits(2):
        x, w = 1-z, z
        def triples(x, w):
            return p[x, y, 0, w].sum(axis=2), p[x, 0, z, w].sum(axis=1)
        left, right = triples(x, w)
        total += ((a*s if z else (-1)**y*a*s*d)*good*left).sum()
        total += ((a*s*d if z else s*d)*good*right).sum()
        total -= (good*left).sum()
        missed = ((a == 0)*abs(d) if z else (d == 0)*abs(a))*abs(s)
        for pair in ((left, right), triples(1, 1)):
            total -= (missed*pair[int(penalty == "C")]).sum()
    total -= 2*(good*triples(1, 1)[0]).sum()
    return float(total/8)


def masks(b, c, overlap):
    return [(1, 1, overlap), (1, 0, b-overlap), (0, 1, c-overlap),
            (0, 0, 1-b-c+overlap)]


def win(a, d, b, c, ell):
    """At 11 both early flags are good. Each table scores exactly two."""
    for sign in (-1, 1):
        for i in (0, 1):
            # One missing setting. Win on both surviving edges.
            yield (sign*(1-i), sign*i, sign*a*(-1)**i, sign*d), (1-b)/2
            yield (sign, sign*(-1)**(1-i), sign*a*(1-i), sign*d*i), (1-c)/2
            # All settings. Perfect on one column and balanced on the other.
            other = (-1)**i
            yield (sign, -sign, sign*a, other), (ell[0]-(2-b-c))/4
            yield (sign, sign, other, sign*d), (ell[1]-(2-b-c))/4


def earlier(x, w, a, d, b, c, u, t):
    """Disjoint late misses. Use the same mask on both settings of a device."""
    p, q = (b-u)/2, (c-t)/2
    for sb, sc, mass in [(1, 0, 1-c), (0, 1, 1-b), (-1, 1, p), (1, -1, q),
                         (1, 1, b+c-1-p-q)]:
        for fair in (-1, 1):
            left = (a*sb, a*sb) if not x else (a*d*sb, -a*d*sb)
            right = (fair*abs(sc), a*d*sc) if w else (d*sc, fair*abs(sc))
            yield left+right, mass/2


def lost(x, w, a, d, b, c, r, v, strength):
    """At least one early miss. Use nested masks to compensate the visible change."""
    for mb, mc, mass in masks(b, c, min(b, c)):
        for i, j, h in product((-1, 1), repeat=3):
            bs, cs = (i, i), (j, h)
            weight = 1.
            if not a and d and w:
                weight += strength*(2*x-1)*i*h*d
            elif not d and a and x:
                bs = (i, -i)
                weight += strength*(2*w-1)*i*j*a
            elif a and not x:
                weight += i*a*r
            elif d and not w:
                weight += j*d*v
            yield (mb*bs[0], mb*bs[1], mc*cs[0], mc*cs[1]), mass*weight/8


def construct(v, rates):
    """Explicit local weights for every early record. No LP is used here."""
    value = floor(v, rates)
    ea, b, c, ed = rates
    r = v/np.sqrt(2)
    # Pad the rates and signed means to the local facet, then thin and flip.
    B, C = max(b, .5), c
    C = max(C, 1.5-B)
    B = max(B, 1.5-C)
    u, t = B*r, C*v
    u = min(B, max(u, 1.5-t))
    t = max(t, 1.5-u)
    k = u+t-1
    early = ea*ed
    budgets = 2*min(B, C)*np.array([ea*(1-ed), ed*(1-ea)])
    strength = min(1., 2*early*max(0., k-.5)/sum(budgets)) if sum(budgets) else 0.
    ell = k-(strength*budgets+2*value)/early if early else [.5, .5]
    weights = np.zeros((2, 2)+(3,)*6)
    for x, w in bancal.bits(2):
        for ia, a in enumerate((1, -1, 0)):
            for id_, d in enumerate((1, -1, 0)):
                mass = (ea/2 if a else 1-ea)*(ed/2 if d else 1-ed)
                if mass == 0:
                    continue
                if not (a and d):
                    seq = lost(x, w, a, d, B, C, u/B, t/C, strength)
                elif x and w:
                    seq = win(a, d, B, C, ell)
                else:
                    seq = earlier(x, w, a, d, B, C, u, t)
                for key, p in seq:
                    weights[(x, w, ia, id_)+tuple(LABEL[s] for s in key)] += p*mass
    for axis, rate, bias in [(4, b/B, B*r/u if u else 1.), (6, c/C, C*v/t if t else 1.)]:
        # Flip both input answers with the same coin, erase both with another.
        if bias < 1:
            flipped = weights.take([1, 0, 2], axis).take([1, 0, 2], axis+1)
            weights = ((1+bias)*weights+(1-bias)*flipped)/2
        if rate < 1:
            moved = np.moveaxis(weights, [axis, axis+1], [-2, -1])
            total = moved.sum(axis=(-2, -1))
            moved *= rate
            moved[..., 2, 2] += (1-rate)*total
    return weights


def table(weights):
    """Independently expand the 2,916 local weights to common outcome laws."""
    p = np.empty((2,)*4+(3,)*4)
    for x, y, z, w in bancal.bits(4):
        p[x, y, z, w] = weights[x, w].sum(axis=(3-y, 5-z)).transpose(0, 2, 3, 1)
    return p


@lru_cache(maxsize=1)
def program():
    m = loss.constraints()
    dif = m[432:]
    ident = sparse.eye(432)
    budget = sparse.kron(sparse.eye(16), np.ones((1, 27)))
    le = sparse.bmat([[dif, -ident, None], [-dif, -ident, None],
                      [None, budget, -2*np.ones((16, 1))]], format="csc")
    eq = sparse.hstack([m[:432], sparse.csc_matrix((432, 433))], format="csc")
    return eq, le


def minimum(p):
    eq, le = program()
    rhs = loss.observed(p)[:432]
    cost = np.zeros(eq.shape[1])
    cost[-1] = 1.
    r = linprog(cost, A_eq=eq, b_eq=rhs, A_ub=le, b_ub=np.zeros(le.shape[0]),
                method="highs-ds", options={"primal_feasibility_tolerance": 1e-9,
                                           "dual_feasibility_tolerance": 1e-9})
    if not r.success:
        raise ArithmeticError(r.message)
    l, h = r.eqlin.marginals, r.ineqlin.marginals
    err = max(abs(eq @ r.x-rhs).max(), (le @ r.x).max(), -r.x.min(), h.max(),
              (eq.T @ l+le.T @ h-cost).max(), abs(l @ rhs-r.fun))
    return float(r.fun), float(err)


@lru_cache(maxsize=1)
def reference():
    return scope.cluster()


def check(v, rates, solve=True):
    target = loss.erased(v*reference()+(1-v)/16, rates)
    weights = construct(v, rates)
    q = table(weights)
    signal = bancal.signal(q)["maximum"]
    lower = max(0., witness(target, "B" if rates[1] <= rates[2] else "C"))
    expected = floor(v, rates)
    err = max(abs(loss.observed(q)-loss.observed(target)).max(), -weights.min(),
              abs(q.sum(axis=(4, 5, 6, 7))-1).max(), abs(signal-expected), abs(lower-expected))
    best = None
    if solve:
        best, residual = minimum(target)
        err = max(err, residual, abs(best-expected))
    return dict(visibility=v, efficiencies=list(rates), fair_score=loss.score(target),
                lower=lower, predicted=expected, attained=signal, optimum=best, error=float(err))


CASES = {
    "lossless": [(v, [1.]*4) for v in loss.LEVELS],
    "fair": [(.90, [e]*4) for e in loss.LEVELS],
    "clean": [(1., [e]*4) for e in loss.LEVELS],
    "near": [(.95, [e]*4) for e in loss.LEVELS],
    "blind": [(1., r) for r in ([0, 1, 1, 1], [1, 1, 1, 0], [1, 0, 1, 1],
                                 [1, 1, 0, 1], [.8, .3, .1, .9])],
    "corners": [(1., r) for r in ([.94, .99, .99, 1], [1, 1, .98, .93],
                                   [.98, .9, .99, .99], [.93, .97, .88, 1],
                                   [.99, .99, .75, .99], [.9, .8, .70, 1])],
}
for j, low in enumerate((0., .84, .92, .975)):
    rng = np.random.default_rng(411+j)
    CASES["mixed"+str(j)] = []
    for row in rng.uniform(low, 1., size=(8, 5)):
        CASES["mixed"+str(j)].append((float(row[0]), row[1:].tolist()))


if __name__ == "__main__":
    for key, cases in CASES.items():
        print(json.dumps({key: [check(*case) for case in cases]}))
