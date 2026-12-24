"""Common radial law for all hydrogen paths, independent of the angular table."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
from . import flight_memory as fm
from .data import sha

rp = fm.rp
ds = fm.ds
C = ds.es.C
ROOT = Path("repo/continuity/hydrogen-flight-conflict.json")
FAMILIES = (
    "fixed",
    "legacy-256",
    "faces",
    "three",
    "five",
    "faces-fast",
    "three-fast",
    "five-fast",
    "faces-full",
    "three-full",
    "five-full",
    "centres",
    "halves",
)
R = ds.es.R


def labels():
    return [
        tuple(t[:3]) for t in json.loads(ROOT.read_bytes())["tests"]["only54"]["edges"]
    ]


def packet(shape, order):
    """Square the compact launch amplitude after adding signed neighbours."""
    if order < 5:
        raise ValueError("Too few polynomial samples")
    offset = (R[shape.i + 1] - R[shape.i]) / 2 if shape.neighbor else 0.0
    cuts = sorted(set(v + s for v in (-offset, offset) for s in (-1.0, 1.0)))
    q, w = roots_legendre(order)
    x = np.concatenate([(a + b + (b - a) * q) / 2 for a, b in zip(cuts, cuts[1:])])
    weight = np.concatenate([(b - a) * w / 2 for a, b in zip(cuts, cuts[1:])])

    def f(t):
        return np.maximum(1 - t * t, 0.0) ** 2

    weight *= (f(x + offset) + shape.neighbor * f(x - offset)) ** 2
    weight /= weight.sum()
    return x, weight


def variance(shape):
    x, w = packet(shape, 12)
    return w @ (x * x)


@lru_cache(maxsize=1024)
def boundary(shape, order):
    """Finite positive nodes with matching moments of the symmetric density."""
    if order not in (2, 3, 5):
        raise ValueError("Only the specified finite interfaces are tested")
    x, w = packet(shape, 12)
    q = np.sqrt(w)
    p = np.zeros_like(q)
    beta = 0.0
    off = []
    for j in range(order - 1):
        v = x * q - beta * p
        beta = np.linalg.norm(v)
        p, q = q, v / beta
        off.append(beta)
    t, u = np.linalg.eigh(np.diag(off, 1) + np.diag(off, -1))
    return (t - t[::-1]) / 2, (u[0] ** 2 + u[0, ::-1] ** 2) / 2


def plan(shape):
    """One event uses the same radial offset for every spin, J and outgoing mode."""
    a = 1 / 256
    paths = [([0], [1]), ([-a, 0, a], [0.25, 0.5, 0.25])]
    for scale in (1 / C, 2 / C, 1.0):
        for order in (2, 3, 5):
            x, w = boundary(shape, order)
            paths.append((scale * x / shape.radius, w))
    d = (R[shape.i + 1] - R[shape.i]) / 2 if shape.neighbor else 0.0
    for width in (d, d / C):
        paths.append(([-width / shape.radius, width / shape.radius], [0.5, 0.5]))
    x = np.unique(np.concatenate([t for t, w in paths]))
    weights = np.zeros((len(paths), len(x)))
    for k, (t, w) in enumerate(paths):
        np.add.at(weights[k], np.searchsorted(x, t), w)
    return x, weights


def readout(d, shape, laws, rates, x, w):
    p = rp.Profile(d, shape)
    a, phase, u = p.inputs(laws, rates)
    travel = (
        p.wave[rp.RESOLVED[laws].astype(int)]
        * np.where(rp.ARC[laws], np.pi, 1.0)[:, None, None, None]
    )
    defect = 0.0
    results = []
    for batch in range(0, len(laws), 8):
        s = slice(batch, batch + 8)
        y = phase[s, None] + x[None, :, None, None, None] * travel[s, None]
        change = rp.return_delta(p.b, a[s, None], y, u[s, None])
        defect = max(
            defect, float(np.max(abs((abs(p.b + change) ** 2).sum(axis=-1) - 1)))
        )
        v = change.reshape(-1, *p.b.shape)
        counts = p.counts(np.take_along_axis(v, p.ix[None], axis=-1), None)
        counts = counts.reshape(len(y), len(x), -1)
        results.append(np.einsum("fx,bxc->fbc", w, counts, optimize=True))
    if not defect < 1e-8:
        raise ArithmeticError("Unbalanced response")
    return np.concatenate(results, axis=1).reshape(len(w), len(laws), -1, 2), defect


def init(folder, extra, nodes):
    global det, paths, reference
    paths = nodes
    reference = rp.stamp(folder, extra)
    det = {
        (n, e): ds.et.search.Detector(folder, extra, n, e)
        for n in fm.BOTH
        for e in (54.4, 54)
    }
    det.update(
        {
            (n, round(54.4 + u, 3)): fm.rb.ks.Offset(extra, n, round(54.4 + u, 3))
            for n in fm.BOTH
            for u in (-0.025, -0.01, 0.01, 0.025)
        }
    )


def run(i):
    path = paths / f"{i:03d}.npz"
    with np.load(path, allow_pickle=False) as rec:
        if int(rec["index"]) != i or json.loads(str(rec["inputs"])) != reference:
            raise ValueError("Stale strengths")
        rates = rec["rate"]
        laws = np.flatnonzero(rates > 0)
        if i == 0:
            laws = np.union1d(laws, np.flatnonzero(rates == 0)[:1])
        center = rec["angular"][laws]
    if not len(laws):
        return dict(ids=laws, fit=sha(path))
    shape = rp.SHAPES[i]
    x, w = plan(shape)
    data = {}
    worst = 0.0
    for k, d in det.items():
        data[k], err = readout(d, shape, laws, rates[laws], x, w)
        worst = max(worst, err)
    results = []
    for h, n in enumerate(fm.BOTH):
        c = data[n, 54.4]
        np.testing.assert_allclose(c[0], center[:, h], rtol=0.0, atol=2e-9)
        for u in (0.01, 0.025):
            data[n, u] = fm.rb.fold(
                data[n, round(54.4 - u, 3)], c, data[n, round(54.4 + u, 3)]
            )
        data[n, 0] = c
    for u, n, k in labels():
        results.append(data[n, u][:, :, k])
    return dict(
        ids=laws,
        fit=sha(path),
        counts=np.stack(results, axis=2),
        defect=worst,
        x=x,
        w=w,
    )


def study(folder, extra, nodes, out, workers, shards):
    out.mkdir(exist_ok=True, parents=True)
    inputs = fm.rb.stamp(folder, extra)
    inputs.update({p.name: sha(p) for p in (Path(__file__), ROOT)})
    todo = []
    for i in range(len(rp.SHAPES)):
        if i % 16 not in shards:
            continue
        path = out / f"{i:03d}.npz"
        if path.exists():
            with np.load(path, allow_pickle=False) as rec:
                if (
                    int(rec["index"]) != i
                    or str(rec["fit"]) != sha(nodes / path.name)
                    or json.loads(str(rec["inputs"])) != inputs
                ):
                    raise ValueError("Stale result")
        else:
            todo.append(i)
    with ProcessPoolExecutor(
        solver_workers(workers), initializer=init, initargs=(folder, extra, nodes)
    ) as pool:
        for j, (i, z) in enumerate(zip(todo, pool.map(run, todo), strict=True), 1):
            tmp = out / f"{i:03d}.tmp.npz"
            np.savez_compressed(tmp, index=i, inputs=json.dumps(inputs), **z)
            tmp.replace(out / f"{i:03d}.npz")
            if j % 5 == 0:
                print(j, len(todo), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "nodes", "out"):
        parser.add_argument(k, type=Path)
    parser.add_argument("workers", type=int)
    parser.add_argument("shards", type=int, nargs="+")
    study(**vars(parser.parse_args()))
