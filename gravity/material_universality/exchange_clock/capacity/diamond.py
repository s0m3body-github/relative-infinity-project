"""Causal scalar response with bounded inputs per event in a finite 1+1 diamond."""
from itertools import product
import sys
import unittest

import numpy as np
from scipy.special import j0
from rip_queue.science import evidence, verdict

DENSITIES = (16, 64, 256, 512)
SHARDS = tuple(range(8))
REPETITIONS = 512
MODES = np.array([1., 2.404825557695773, 3.8317059702075125])
RULES = ("full", "nearest", "uniform", "stratified")
K = 16


def quadrants(u, v):
    return 4*np.minimum((4*u).astype(int), 3) + np.minimum((4*v).astype(int), 3)


def contacts(u, v, rng):
    # Coordinates are fractions of the two null lengths from source to event.
    n = len(u)
    short = np.argpartition((1-u)*(1-v), K-1)[:K]
    uniform = rng.choice(n, K, replace=False)
    weights = np.full(K, n/K)
    bins = quadrants(u, v)
    # Minimum independent mark is uniform in each occupied stratum.
    best = np.full(K, 2.)
    marks = rng.random(n)
    np.minimum.at(best, bins, marks)
    pick = np.flatnonzero(marks == best[bins])
    return ((short, weights), (uniform, weights),
            (pick, np.bincount(bins, minlength=K)[bins[pick]]))


def propagate(u, v, end_u, end_v, mu, rng):
    # mu = intensity times invariant diamond volume. MODES = m * proper interval.
    # Return twice the retarded response for a fixed impulse at the lower corner.
    order = np.argsort(u)
    u, v = np.r_[np.asarray(u)[order], end_u], np.r_[np.asarray(v)[order], end_v]
    z = -MODES**2/(4*mu)
    state = np.ones((len(u), len(RULES), len(z)))
    for i in range(len(u)):
        past = np.flatnonzero(v[:i] < v[i])
        if len(past) <= K:
            state[i] += z * state[past].sum(axis=0)
            continue
        state[i, 0] += z * state[past, 0].sum(axis=0)
        choices = contacts(u[past]/u[i], v[past]/v[i], rng)
        for k, (ids, w) in enumerate(choices, 1):
            state[i, k] += z * (w @ state[past[ids], k])
    return state[-1]


def trial(mu, shard):
    rng = np.random.default_rng([90210, mu, shard])
    responses = []
    for _ in range(REPETITIONS):
        points = rng.random((2, rng.poisson(mu)))
        responses.append(propagate(*points, 1., 1., mu, rng).tolist())
    return dict(mu=mu, shard=shard, responses=responses)


def limits():
    # Irreducible contribution from the final sampling, using the exact mean
    # field and a dense Poisson past. Integrate with two quadrature orders.
    def integrate(n):
        node, w = np.polynomial.legendre.leggauss(n)
        w = np.outer(w/2, w/2)
        def variance(x, u, v):
            y = j0(x*np.sqrt(np.outer(u, v)))
            return np.sum(w*(y-np.sum(w*y))**2)
        t = (node+1)/2
        return np.array([[(x*x/4)**2 * variance(x, t, t)/K,
                          (x*x/4)**2 * sum(variance(x, (i+t)/4, (j+t)/4)
                                            for i, j in product(range(4), repeat=2))/K**2]
                         for x in MODES])
    a, b = integrate(24), integrate(48)
    np.testing.assert_allclose(a, b, atol=1.e-14, rtol=1.e-12)
    return b.tolist()


def reduce(packets):
    todo = set(product(DENSITIES, SHARDS))
    data = {n: [] for n in DENSITIES}
    for p, f in packets:
        a = f["diamond.json"]
        key = (a["mu"], a["shard"])
        arr = np.asarray(a["responses"])
        if (key not in todo or key != (p["mu"], p["shard"]) or
                arr.shape != (REPETITIONS, 4, 3) or not np.isfinite(arr).all()):
            raise ValueError("unexpected trial")
        todo.remove(key)
        data[a["mu"]].append((a["shard"], arr))
    if todo:
        raise ValueError("missing trials")
    rows = {}
    for n, batches in data.items():
        samples = np.concatenate([a for _, a in sorted(batches)])
        def stats(y):
            return dict(mean=y.mean(axis=0).tolist(),
                        se=(y.std(axis=0, ddof=1)/np.sqrt(len(y))).tolist())
        result = {}
        for i, name in enumerate(RULES):
            y = samples[:, i]
            result[name] = dict(field=stats(y), square=stats(y*y),
                                difference=stats(y-samples[:, 0]),
                                excess_square=stats(y*y-samples[:, 0]**2))
        rows[str(n)] = result
    return dict(modes=MODES.tolist(), reference=j0(MODES).tolist(), rows=rows,
                samples=REPETITIONS*len(SHARDS), variance_limits=limits())


if __name__ == "__main__":
    if sys.argv[1] == "reduce":
        from rip_queue.parallel_reductions import parents
        packets, hashes = parents("capacity-diamond")
        evidence("readings", dict(reduce(packets), inputs=hashes))
    else:
        from . import test_diamond
        suite = unittest.defaultTestLoader.loadTestsFromModule(test_diamond)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise ValueError("causal checks")
        evidence("diamond", trial(*map(int, sys.argv[1:])))
    verdict("diagnostic")
