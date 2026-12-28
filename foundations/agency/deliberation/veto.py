"""GHZ-controlled first arrivals, local error, fresh proposals and return paths."""
from fractions import Fraction as F
from itertools import product
from math import log2

import numpy as np

from . import learner

TRIPLES = tuple(product((0, 1), repeat=3))
SETTINGS = tuple(x for x in TRIPLES if sum(x) % 2 == 0)
SIGNS = np.array([(-1)**sum(x) for x in TRIPLES])
MODES = ("live", "bypass", "wire", "donor", "late", "goal", "cut")


def tensor(terms):
    x, y, z = terms
    return np.kron(x, np.kron(y, z))


def measure(setting, visibility):
    """Project the dephased triple in local eigenbases. No joint sampler in a site."""
    rho = np.zeros((8, 8), complex)
    rho[0, 0] = rho[7, 7] = .5
    rho[0, 7] = rho[7, 0] = float(visibility)/2
    basis = tensor([np.array([[1, 1], [1j**k, -1j**k]])/np.sqrt(2) for k in setting])
    return dict(zip(TRIPLES, np.diag(basis.conj().T @ rho @ basis).real.tolist()))


def coefficients(q, error, horizon):
    gain = q*(1-2*error)
    if gain == 1:
        return 0, 1
    return (1-q)*(1-gain**horizon)/(1-gain), gain**horizon


def statistic(q, error, horizon, visibility):
    offset, gain = coefficients(q, error, horizon)
    return visibility*gain**3 - offset**3*F(1, 2)


def returned(m, error, depth, mode, flip):
    """Two columns indexed by local initial order. Send only the report to choose()."""
    weights = (1.,)*4
    channel = np.eye(2)
    for t in range(depth):
        kernel = np.zeros((2, 2))
        for order in range(2):
            if mode == "wire":
                bit = order
            else:
                view = learner.step(weights, learner.ANCHOR, order)
                bit = view.report ^ int(flip and t == 0)
                if mode == "bypass":
                    bit = learner.direct(view, order)
            for u, wrong, donor in product((0, 1), repeat=3):
                # m=0 is the always-one reference. Average the OR exactly.
                blank = 2.**(-m) if m else 0.
                mass = (1-blank if u else blank)*(error if wrong else 1-error)/2
                delivered = (donor if mode == "donor" else bit) ^ wrong
                if mode in ("late", "cut"):
                    delivered = 0  # one slot, missed reports discarded
                new = learner.choose(delivered, int(mode == "goal"), u)
                kernel[new, order] += mass
        channel = kernel @ channel
        if mode != "wire":
            weights = learner.learn(weights, learner.ANCHOR, view, 1)
    return channel


def affine(q, e, depth, mode, flip):
    if mode in ("cut", "late"):
        return 1, 0
    if mode == "donor":
        return 1-q, 0
    gain = q*(1-2*e)*(-1 if mode == "goal" else 1)
    offset = 1 if gain == 1 else sum(gain**t for t in range(depth))
    slope = gain**depth
    if flip and mode in ("goal", "live"):
        slope = -slope
    return (1-q)*offset, slope


def verify(m, error, v, mode, depth):
    q = 1-F(1, 2**m) if m else F(1)
    plain, flip = [returned(m, float(error), depth, mode, f) for f in (0, 1)]
    a, b = affine(q, error, depth, mode, False)
    _, flipped = affine(q, error, depth, mode, True)
    shifts = []
    observed = [[], []]
    residual = pair = 0.
    for i, setting in enumerate(SETTINGS):
        eta = 1 if i == 0 else -1
        born = np.array(list(measure(setting, v).values()))
        laws = []
        for j, first in enumerate((plain, flip)):
            channel = tensor([first, plain, plain])
            distribution = channel @ born
            laws.append(distribution)
            control = channel @ (np.ones(8)/8)
            observed[j].append(eta*float(SIGNS @ distribution))
            d = float(v*b**2*(flipped if j else b))
            theory = np.array([np.prod([1+(-1)**x*float(a) for x in bits])
                               for bits in TRIPLES])/8 + eta*d*SIGNS/8
            residual = max(residual, abs(distribution.sum()-1), -distribution.min(),
                           np.max(abs(theory-distribution)))
            for axis in range(3):
                reduced = (distribution-control).reshape(2, 2, 2).sum(axis=axis)
                pair = max(pair, abs(reduced).max())
        shifts.append(float(abs(laws[0]-laws[1]).sum()/2))
    scores = [sum(x)/4 for x in observed]
    benchmark = [v*b*b*k-a**3*F(1, 2) for k in (b, flipped)]
    residual = max(residual, pair, max(abs(t-float(c)) for t, c in zip(scores, benchmark)),
                   max(abs(x-float(abs(v*b*b*(b-flipped))/2)) for x in shifts))
    return dict(m=m, error=float(error), v=float(v), mode=mode, depth=depth,
                score=scores[0], altered=scores[1], shift=max(shifts), pair=float(pair),
                outside=abs(benchmark[0]) > F(1, 2), residual=float(residual),
                flags=["distribution"] if residual > 2e-12 else [])


def entropy(x):
    return -sum(t*log2(t) for t in (x, 1-x) if t)


def horizon(h):
    m = 1
    while statistic(1-F(1, 2**m), 0, h, 1) <= F(1, 2):
        m += 1
    q = 1-F(1, 2**m)
    b = q**h
    return dict(depth=h, needed=m, per_site=m*h, retained=float(b),
                score=float(statistic(q, 0, h, 1)),
                previous=float(statistic(1-F(1, 2**(m-1)), 0, h, 1)),
                mutual_bits=entropy(float(b/2))-.5*entropy(float(b)),
                pivotal=float(q**(h-1)/2**m), flags=[])
