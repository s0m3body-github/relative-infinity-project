"""A timing allowance, two imperfect triples and the full four-station record.

Axis order xyzwabcd. The LP drops all causal assumptions except the win cap,
and uses the original Born projectors. The witness constructs a physical
response table in the smaller, specified class.
"""

from itertools import product
from math import sqrt
import numpy as np
from scipy import sparse
from scipy.optimize import linprog
from scipy.stats import binom
from . import bancal, scope


def bits(n):
    return product((0, 1), repeat=n)


def parameters(eta, tau, eps_b, eps_c):
    if not all(0 <= p <= 1 for p in (eta, tau, eps_b, eps_c)):
        raise ValueError("Visibility, contact probability and TV limits must be in [0,1]")
    return eta / sqrt(2), (1 + tau) / 2


def bounds(eta, tau, eps_b, eps_c):
    r, cap = parameters(eta, tau, eps_b, eps_c)
    return max(0, (r + eta - 1 - cap) / 2 - eps_b - eps_c), max(0, (r - cap) / 2)


def witness(eta, tau, eps_b, eps_c):
    r, cap = parameters(eta, tau, eps_b, eps_c)
    ell = min(r, cap)
    # Spend only as much of each tolerance as can reduce the signal.
    excess = max(0, r + eta - 1 - ell)
    db = min(2 * eps_b, excess)
    dc = min(2 * eps_c, excess - db)
    rb, vc = r - db, eta - dc
    k = max(ell, rb + vc - 1)
    out = np.zeros((2,) * 8)
    for x, w, a, d in bits(4):
        if x == w == 1:
            # Uniform local quadruple weighted by the two aligned parities.
            local = min(ell, 0.5)
            contact = max(0, 2 * ell - 1)
            for b0, b1, c0, c1 in bits(4):
                signed = (-1)**(a+c0)*((-1)**b0-(-1)**b1) + (-1)**(d+c1)*((-1)**b0+(-1)**b1)
                mass = (1 - contact) * (1 + local * signed) / 64
                for y, z in bits(2):
                    out[x, y, z, w, a, (b0,b1)[y], (c0,c1)[z], d] += mass
            for y, z, b in bits(3):
                c = b ^ (d if z else a ^ y)
                out[x, y, z, w, a, b, c, d] += contact / 8
        else:
            # Distribute a pair of signs in advance plus one independent fair bit.
            for u, v, spare in bits(3):
                mass = (1 + (-1)**u*rb + (-1)**v*vc + (-1)**(u+v)*k) / 32
                for y, z in bits(2):
                    b = u ^ a ^ (x & (y ^ d))
                    c = v ^ d ^ (a & w) if z == w else spare
                    out[x, y, z, w, a, b, c, d] += mass
    return out


def wins(table):
    # Uniform y,z at x=w=1. The early signs are never postselected.
    return sum(table[1, y, z, 1, a, b, b ^ (d if z else a ^ y), d]
               for y, z, a, b, d in bits(5)) / 4


def distances(table, target):
    def worst(diff):
        return np.abs(diff.reshape(16, -1)).sum(axis=1).max() / 2

    delta = table - target
    return (bancal.signal(table)["maximum"], worst(delta),
            worst(delta.sum(axis=6)), worst(delta.sum(axis=5)))


def relaxed_minima(target, tau, eps_b, eps_c):
    """Even a different, arbitrary joint table per setting cannot beat the bounds."""
    # The tensor with an extra trailing axis maps 256 columns to linear observables.
    eye = np.eye(256).reshape((2,)*8 + (256,))
    width = 256 + 2
    blocks = []
    rhs = []

    def tv(matrix, count, *, limit=None, col=None, difference=False):
        nonlocal width
        m = matrix.reshape(-1, 256)
        # Differences between settings use zero. Distances from Born use the target,
        # whether they are capped by the user or minimized by the solver.
        offset = np.zeros(len(m)) if difference else m @ target.ravel()
        # One auxiliary variable per absolute difference.
        start = width
        width += len(m)
        for sign in (-1, 1):
            blocks.append(sparse.hstack([sign*sparse.csr_matrix(m),
                                        sparse.csr_matrix((len(m), start-256)), -sparse.eye(len(m))]))
            rhs.append(sign * offset)
        budget = np.zeros((count, start))
        if col is not None:
            budget[:, col] = -2
        sums = sparse.kron(sparse.eye(count), np.ones((1, len(m)//count)))
        blocks.append(sparse.hstack([sparse.csr_matrix(budget), sums]))
        rhs.append(np.full(count, 0 if col is not None else 2*limit))

    tv(eye.sum(axis=6), 16, limit=eps_b)
    tv(eye.sum(axis=5), 16, limit=eps_c)
    for axis in range(4):
        r = np.moveaxis(eye.sum(axis=4+axis), axis, 0)
        tv(r[0] - r[1], 8, col=256, difference=True)
    tv(eye, 16, col=257)
    blocks.append(sparse.csr_matrix(wins(eye)[None, :]))
    rhs.append([(3+tau)/4])

    def pad(m):
        return sparse.hstack([m, sparse.csr_matrix((m.shape[0], width-m.shape[1]))])

    ub = sparse.vstack([pad(m) for m in blocks], format="csr")
    eq = pad(sparse.csr_matrix(eye.reshape(16, 16, 256).sum(axis=1)))
    answers = []
    for col in (256, 257):
        cost = np.zeros(width)
        cost[col] = 1
        result = linprog(cost, A_ub=ub, b_ub=np.concatenate(rhs), A_eq=eq, b_eq=np.ones(16),
                         method="highs", options={"primal_feasibility_tolerance": 1e-9,
                                                   "dual_feasibility_tolerance": 1e-9})
        if not result.success:
            raise ArithmeticError(result.message)
        answers.append(result.fun)
    return answers


def check(eta, tau, eps_b, eps_c):
    table = witness(eta, tau, eps_b, eps_c)
    target = eta * scope.cluster() + (1 - eta) / 16
    sig, full, b, c = distances(table, target)
    lp = relaxed_minima(target, tau, eps_b, eps_c)
    exact = bounds(eta, tau, eps_b, eps_c)
    error = max(abs(table.sum(axis=(4, 5, 6, 7)) - 1).max(), -table.min(),
                b - eps_b, c - eps_c, wins(table) - (3+tau)/4,
                np.max(np.abs(np.array([[sig, full], lp]) - exact)))
    return dict(visibility=eta, contact=tau, eps_b=eps_b, eps_c=eps_c, signal=sig,
                full=full, relaxed=lp, max_error=error)


def trial_test(n, eta, tau, alpha=0.05):
    """One fixed sample, uniform late inputs, upper-tail test of conditional locality."""
    r, cap = parameters(eta, tau, 0, 0)
    if n < 1 or not 0 < alpha < 1:
        raise ValueError("Require positive sample size and interior significance level")
    if r <= cap:
        return None
    p, q = (1+cap)/2, (1+r)/2
    k = int(binom.isf(alpha, n, p)) + 1
    size = binom.sf(k-1, n, p)
    power = binom.sf(k-1, n, q)
    mix = (alpha - size)/binom.pmf(k-1, n, p)
    if not 0 <= mix <= 1:
        raise ArithmeticError("Unresolved binomial threshold")
    return dict(n=n, visibility=eta, contact=tau, threshold=k, size=size, power=power,
                tie_at_previous=mix, power_randomized=power + mix*binom.pmf(k-1, n, q))


LEVELS = dict(ideal=1., critical=6/(4+2*sqrt(2)), white=0.8, threshold=1/sqrt(2),
              mixed=0.95, dark=0., offgrid=0.912345)


def sweep(eta):
    for tau in (0., 0.1, 0.25, sqrt(2)-1, 1.):
        edge = bounds(eta, tau, 0, 0)[0] / 2
        for eb, ec in sorted({(0., 0.), (0.02, 0.), (0., 0.04), (0.012, 0.007),
                              (edge, edge), (0.1, 0.15)}):
            yield check(eta, tau, eb, ec)


def sampling():
    return [trial_test(n, v, tau)
            for n in (256, 1024, 4096) for v in (1., 0.95, 0.8) for tau in (0., 0.1)]


if __name__ == "__main__":
    import json
    from pathlib import Path

    reference = json.loads(Path(__file__).with_suffix(".json").read_bytes())
    rows = [r for eta in LEVELS.values() for r in sweep(eta)]
    if len(rows) != reference["audit"]["cases"] or any(not r["max_error"] <= 1e-9 for r in rows):
        raise SystemExit("Full record, signalling, marginal or coverage mismatch")
    for found, expected in zip(sampling(), reference["samples"], strict=True):
        if not found or found.keys() != expected.keys():
            raise SystemExit("Missing sample forecast")
        for key in found:
            np.testing.assert_allclose(found[key], expected[key], rtol=0, atol=1e-10)
    print(f"{len(rows)} cases, {2*len(rows)} minima, maximum error "
          f"{max(r['max_error'] for r in rows):.3g}, {len(reference['samples'])} forecasts")
