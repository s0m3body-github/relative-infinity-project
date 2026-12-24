"""Two impulses share one scalar field. The receiver probes it without reinjection."""
from itertools import product
import sys
import unittest

import numpy as np
from scipy.special import j0
from rip_queue.science import evidence, verdict
from .diamond import MODES

DENSITIES = (64, 256, 512, 1024)
SIDES = (2, 4, 8)
OFFSETS = (0, 2, 5, 8)
SHARDS = tuple(range(8))
REPS = 384
RULES = ("full", "uniform", "shared", "active")
# First point and a separate fixed 3 by 3 rectangular receiver in (t,x).
PROBES = np.array([(1., 1.)] + [(t+x, t-x) for t, x in product(
    (12/16, 13/16, 14/16), (-1/16, 0., 1/16))])


def reference(d, probes=PROBES):
    delta = probes[:, None, :] - np.array([[0., d], [d, 0.]])
    return np.all(delta >= 0, axis=-1)[..., None] * j0(
        np.sqrt(np.maximum(0., np.prod(delta, axis=-1)))[..., None]*MODES)


def select(ids, bins, marks, k):
    if len(ids) <= k:
        return ids, np.ones(len(ids))
    labels = bins[ids]
    low = np.full(k, 2.)
    np.minimum.at(low, labels, marks[ids])
    chosen = ids[marks[ids] == low[labels]]
    return chosen, np.bincount(labels, minlength=k)[bins[chosen]]


def field(points, mu, d, side, seed, rapidity=0.):
    rng = np.random.default_rng(seed)
    boost = np.exp([rapidity, -rapidity])
    src = np.array([[0., d], [d, 0.]])*boost
    n = len(points)
    q = np.vstack((points[np.argsort(points[:, 0])], PROBES))*boost
    hit = (q[:, None] >= src).all(axis=2)
    enabled = np.column_stack((hit, hit.any(axis=1)))
    direct = np.column_stack((hit, hit[:, 0].astype(int)-hit[:, 1]))
    a = np.broadcast_to(direct[:, None, :, None], (len(q), 4, 3, 3)).astype(float)
    weight = -MODES**2/(4*mu)
    u, v = q.T
    k = side**2
    fan = np.zeros(n, int)
    total = used = peak = 0
    for i, (x, y) in enumerate(q):
        end = min(i, n)
        past = np.flatnonzero((u[:end] < x) & (v[:end] < y))
        size = len(past)
        total += size
        if size <= k:
            a[i] += weight*a[past].sum(axis=0)
            take = past
        else:
            a[i, 0] += weight*a[past, 0].sum(axis=0)
            # Draw marks for all candidates, including the ones with no source.
            marks = rng.random(size)
            sample = past[np.argpartition(marks, k-1)[:k]]
            a[i, 1] += weight*(size/k)*a[sample, 1].sum(axis=0)
            labels = side*(side*u[past]/x).astype(int) + (side*v[past]/y).astype(int)
            ids = np.arange(size)
            chosen, counts = select(ids, labels, marks, k)
            take = past[chosen]
            a[i, 2] += weight*(a[take, 2]*counts[:, None, None]).sum(axis=0)
            # Isolated A, isolated B, and the signed pair are separate trials
            # with identical coordinates and marks. Here selection is adaptive.
            for j in range(3):
                subset = ids[enabled[past, j]]
                ix, w = select(subset, labels, marks, k)
                a[i, 3, j] += weight*(w @ a[past[ix], 3, j])
        used += len(take)
        peak = max(peak, len(take))
        fan[take] += 1
    work = dict(events=n, receiver_queries=len(PROBES),
                past_candidates=total, retained=used, max_retained=peak,
                max_outgoing=int(fan.max(initial=0)), counters=k)
    return a[n:].transpose(1, 0, 2, 3), work


def readouts(values):
    return dict(coherent=values.mean(axis=0)**2, power=(values**2).mean(axis=0))


def metrics(x):
    first, aperture = x[:, 0], x[:, 1:].transpose(1, 0, 2, 3)
    dark = first[:, 2]
    single = first[:, 0]
    return dict(single=single, single_square=single**2, dark=dark, dark_square=dark**2,
                broken=(dark - single + first[:, 1])**2,
                bright_square=(first[:, 0]+first[:, 1])**2,
                aperture_field=aperture[:, :, 2].mean(axis=0),
                **readouts(aperture[:, :, 2]))


def moments(values):
    a = np.asarray(values)
    return [a.sum(axis=0).tolist(), (a*a).sum(axis=0).tolist()]


def collect(batches, samples):
    t, t2 = np.sum(batches, axis=0)
    mean = t/samples
    se = np.sqrt(np.maximum(0., t2 - t*mean)/((samples-1)*samples))
    return dict(mean=mean.tolist(), se=se.tolist())


def trial(mu, side, offset, shard):
    # The same geometries across offsets and budgets, independent shards.
    gen = np.random.default_rng([72361, mu, shard])
    records, costs = [], []
    for _ in range(REPS):
        p = gen.random((gen.poisson(mu), 2))
        x, work = field(p, mu, offset/16, side, gen.integers(2**62))
        if work["max_retained"] > side**2:
            raise ValueError("incoming cap")
        m = metrics(x)
        if m["broken"][:3].max() > 1.e-19 or not np.isfinite(x).all():
            raise ValueError("linearity")
        records.append(m)
        costs.append(work)
    values = {k: np.stack([r[k] for r in records]) for k in records[0]}
    for k in ("single", "dark_square", "power", "coherent", "single_square"):
        a = values[k]
        values[k+"_minus_full"] = a-a[:, :1]
    values["power_minus_coherent"] = values["power"]-values["coherent"]
    return dict(key=[mu, side, offset, shard], samples=REPS,
                moments={k:moments(a) for k, a in values.items()},
                costs={k:moments([r[k] for r in costs]) for k in costs[0]})


def reduce(packets):
    todo = set(product(DENSITIES, SIDES, OFFSETS, SHARDS))
    data = {}
    for p, files in packets:
        a = files["overlap.json"]
        key = tuple(p[k] for k in ("mu", "side", "offset", "shard"))
        if key not in todo or key != tuple(a["key"]) or a["samples"] != REPS:
            raise ValueError("unexpected run")
        todo.remove(key)
        data.setdefault(key[:3], {})[key[3]] = a
    if todo:
        raise ValueError("incomplete")
    rows = {}
    for key, group in sorted(data.items()):
        n = REPS*len(SHARDS)
        def merged(name):
            return {k:collect([group[j][name][k] for j in SHARDS], n) for k in group[0][name]}
        stats = merged("moments")
        if np.max(stats["broken"]["mean"][:3]) > 1.e-19:
            raise ValueError("unexpected loss of linearity")
        rows["/".join(map(str, key))] = dict(stats=stats, costs=merged("costs"))
    return dict(rules=RULES, modes=MODES.tolist(), samples=REPS*len(SHARDS),
                reference={str(d):reference(d/16).tolist() for d in OFFSETS}, rows=rows)


if __name__ == "__main__":
    if sys.argv[1] == "reduce":
        from rip_queue.parallel_reductions import parents
        packets, hashes = parents("capacity-overlap")
        evidence("readings", dict(reduce(packets), inputs=hashes))
    else:
        from . import test_overlap
        suite = unittest.defaultTestLoader.loadTestsFromModule(test_overlap)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise ValueError("two-source checks")
        evidence("overlap", trial(*map(int, sys.argv[1:])))
    verdict("diagnostic")
