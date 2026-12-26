"""What angular information restores the weak conserved-source numerator?"""
import csv
from fractions import Fraction
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

DATA = Path("gravity/budget_exchange")
INPUTS = [DATA/"observations.csv", DATA/"results/comparisons.csv"]
BOOSTS = (0., .3, -.6, .85)


def axes(tag):
    if tag == "cube":
        return np.eye(3)
    if tag != "icosa":
        raise ValueError(tag)
    g = (1+sqrt(5))/2
    return np.array([np.roll([0., s, g], j) for j in range(3)
                     for s in (-1., 1.)])/sqrt(1+g*g)


def design(lines):
    z = np.einsum("ni,nj->nij", lines, lines).reshape(len(lines), 9)
    return dict(rank=int(np.linalg.matrix_rank(z)), gram=(z@z.T).tolist())


def dot(p, q):
    return p[0]*q[0]-p[1:]@q[1:]


def reference(p, q):
    return (2*dot(p, q)**2-dot(p, p)*dot(q, q))/(p[0]*q[0])


def scalar(p, s):
    return p[0]+(s-1)*(p[1:]@p[1:])/p[0]


def records(p, lines):
    x = lines@p[1:]
    return p[0], x, x**2/p[0]


def directional(p, q, lines, current=True):
    e, x, a = records(p, lines)
    f, y, b = records(q, lines)
    u, v = 3*a.mean(), 3*b.mean()
    load = e*f+u*f+e*v-2*u*v+15*(a*b).mean()
    return load-12*(x*y).mean() if current else load


def boost(p, beta):
    if not np.any(beta):
        return p.copy()
    gamma = 1/sqrt(1-beta@beta)
    z = p[1:]@beta
    return np.r_[gamma*(p[0]+z), p[1:]+beta*(gamma*p[0]+(gamma-1)*z/(beta@beta))]


def ambiguity():
    # Directional null contractions of incoherent mixtures add linearly.
    lines = axes("icosa")
    lines = np.vstack([lines, -lines])
    static = [np.array([4., 0., 0., 0.])]
    beams = [np.r_[.5, v*.5] for v in np.vstack([np.eye(3), -np.eye(3)])]
    target = np.array([1., 0., 0., 0.])
    projections, read = [], []
    for group in (static, beams):
        projections.append(sum((p[0]-lines@p[1:])**2/p[0] for p in group))
        read.append(sum(directional(p, target, lines) for p in group))
    return dict(rest=read, null=[v.tolist() for v in projections],
                projection_difference=np.max(abs(projections[0]-projections[1])), flags=[])


def optical():
    with INPUTS[0].open() as source, INPUTS[1].open() as old:
        observations, archived = list(csv.DictReader(source)), list(csv.DictReader(old))
    results, flags = [], []
    for case in observations:
        target = Fraction(case["gamma"])
        error = Fraction(case["quoted_error"])
        rows = []
        for s in range(3):
            residual = s-1-target
            previous, = [v for v in archived if v["study"] == case["study"] and int(v["model_k"]) == s-1]
            score = residual/error
            if (residual != -Fraction(previous["data_minus_model"]) or
                    score != -Fraction(previous["residual_in_quoted_errors"])):
                flags.append(case["study"])
            rows.append(dict(s=s, gamma=s-1, residual=float(residual), sigma=float(score),
                             passes=abs(score) <= 2))
        results.append(dict(case=case, rows=rows))
    return dict(observations=results, flags=flags)


def trial(index, boost_index):
    lines, cubic = axes("icosa"), axes("cube")
    rotation = Rotation.from_rotvec(index*np.array([.213, -.491, .397]))
    x, y, z = rotation.as_matrix()
    beta = BOOSTS[boost_index]*(x+2*y-z)/sqrt(6)
    # Unit energy before boosting, both signs of velocity, one generic massive pair.
    momenta = [np.r_[1., v] for v in (0*x, .3*x, .8*y, -.3*x, x, -x, y, .4*(x+y+z))]
    moved = [boost(p, beta) for p in momenta]
    data, error, reverse, invariance, no_current, coarse = [], 0., 0., 0., 0., 0.
    scalar_errors = np.zeros(3)
    for i, p in enumerate(moved):
        for j, q in enumerate(moved):
            value = directional(p, q, lines)
            expected = reference(p, q)
            base = directional(momenta[i], momenta[j], lines)
            error = max(error, abs(value-expected))
            reverse = max(reverse, abs(value-directional(q, p, lines)))
            invariance = max(invariance, abs(value*p[0]*q[0]-base))
            coarse = max(coarse, abs(directional(p, q, cubic)-expected))
            no_current = max(no_current, abs(directional(p, q, lines, False)-expected))
            scalar_errors = np.maximum(scalar_errors, [abs(scalar(p, s)*scalar(q, s)-expected)
                                                        for s in range(3)])
            if j >= i:
                data.append([i, j, value, expected])
    flags = []
    if max(error, reverse, invariance) > 1e-10:
        flags.append("direction")
    if min(coarse, no_current, min(scalar_errors)) < .01:
        flags.append("adverse")
    return dict(orientation=index, beta=beta.tolist(), momenta=[p.tolist() for p in moved],
                values=data, error=error, reciprocal=reverse, invariant=invariance,
                cube=coarse, no_current=no_current, scalar=scalar_errors.tolist(), flags=flags)
