"""Local exchange on two families of null rays with a fixed, finite source width."""
from itertools import product
import sys
import unittest

import numpy as np
from scipy.special import j0
from rip_queue.science import evidence, verdict
from .overlap import MODES, PROBES, OFFSETS, moments, collect

SIZES = (32, 64, 128, 256)
LAYOUTS = ("matched", "free", "wide")
SHARDS = tuple(range(4))
BITS = (None, 12, 18, 24)
REPS = 64
WIDTH = 1/16


def ramp(b, d):
    return np.clip((b-d)/WIDTH, 0., 1.)


def reference(d):
    # Superpose the exact step Green responses across the incoming window.
    def quadrature(n):
        node, w = np.polynomial.legendre.leggauss(n)
        shift = d+WIDTH*(node+1)/2
        u, v = PROBES.T[:, :, None]
        area = np.stack((u*(v-shift), (u-shift)*v), axis=1)
        return (j0(MODES[None, :, None, None]*np.sqrt(area[:, None])) @ (w/2))
    r = quadrature(32)
    np.testing.assert_allclose(r, quadrature(16), atol=1.e-14, rtol=0.)
    return r


def mesh(n, layout, seeds):
    def pair(seed):
        rng = np.random.default_rng(seed) if seed is not None else None
        def grid(m):
            x = np.arange(m+1, dtype=float)
            if rng is not None:
                mask = np.arange(m+1) % (m//16) != 0
                x[mask] += rng.uniform(-.375, .375, mask.sum())
            return x/m
        u = grid(2*n if layout == "wide" else n)
        return u, u if layout == "matched" else grid(n)
    return tuple(np.stack(a) for a in zip(*(pair(s) for s in seeds)))


def solve(u, v, d, rapidity=0., retain=False):
    # Axes are sample, u, v, precision, mass and preparation A, B, A-B.
    # A passively transformed setup has transformed incident profiles as well.
    b, nu, nv = len(u), u.shape[1]-1, v.shape[1]-1
    du = np.diff(u, axis=1)*np.exp(rapidity)
    dv = np.diff(v, axis=1)*np.exp(-rapidity)
    f = np.empty((b, nu+1, nv+1, len(BITS), len(MODES), 3))
    scale = np.exp2(BITS[1:])[:, None, None]
    def quantize(x):
        fixed = x[..., 1:, :, :]
        fixed[:] = np.rint(np.clip(fixed, -4., 4.)*scale)/scale
    f[:, 0] = ramp(v, d)[:, :, None, None, None]*np.array([1., 0., 1.])
    f[:, :, 0] = ramp(u, d)[:, :, None, None, None]*np.array([0., 1., -1.])
    quantize(f[:, 0])
    quantize(f[:, :, 0])
    clipped = np.zeros((b, len(BITS)), dtype=int)
    for k in range(2, nu+nv+1):
        i = np.arange(max(1, k-nv), min(nu, k-1)+1)
        j = k-i
        t2 = (du[:, i-1]*dv[:, j-1])[:, :, None, None, None]*(MODES[:, None]**2/16)
        current = (1-t2)/(1+t2)*(f[:, i-1, j]+f[:, i, j-1])-f[:, i-1, j-1]
        clipped[:, 1:] += (abs(current[:, :, 1:]) > 4.).sum(axis=(1, 3, 4))
        quantize(current)
        f[:, i, j] = current
    def flux(r, l):
        right = (r[:, :-1]+r[:, 1:])/2
        left = 2*np.diff(l, axis=1)/MODES[:, None]
        return ((right**2*dv[:, :, None, None, None]).sum(axis=1)
                + (left**2/du[:, :, None, None, None]).sum(axis=1))
    incoming = flux(f[:, 0], f[:, :, 0])
    outgoing = flux(f[:, -1], f[:, :, -1])
    residual = outgoing/incoming-1
    if not retain:
        f = f[:, (PROBES[:, 0]*nu).astype(int), (PROBES[:, 1]*nv).astype(int)]
    return f, residual, clipped


def score(u, v, d, ref):
    f, flux, clipped = solve(u, v, d)
    if np.max(abs(flux[:, 0])) > 1.e-8 or not np.isfinite(f).all():
        raise ValueError("unrounded transport")
    first = f[:, 0]
    target = ref[0, :, 0]
    dark = first[..., 2]
    region = f[:, 1:, :, :, 2]
    err = f[..., :2] - ref[:, None]
    return dict(single=first[..., 0], bias=first[..., 0]-target,
                squared_error=(err**2).mean(axis=(1, 4)),
                dark=dark, dark_square=dark**2,
                broken=(first[..., 0]-first[..., 1]-dark)**2,
                coherent=region.mean(axis=1)**2, power=(region**2).mean(axis=1),
                flux=flux[..., 2], abs_flux=abs(flux[..., 2]), clipped=clipped)


def trial(n, layout, offset, shard):
    d = offset/16
    ref = reference(d)
    batches = []
    for i in range(0, REPS, 8):
        seeds = [[9191, n, shard, j] for j in range(i, i+8)]
        batches.append(score(*mesh(n, layout, seeds), d, ref))
    sums = {k:moments(np.concatenate([a[k] for a in batches])) for k in batches[0]}
    regular = score(*mesh(n, layout, [None]), d, ref)
    return dict(key=[n, layout, offset, shard], samples=REPS, moments=sums,
                regular={k:x[0].tolist() for k, x in regular.items()})


def reduce(packets):
    todo = set(product(SIZES, LAYOUTS, OFFSETS, SHARDS))
    data = {}
    for p, files in packets:
        a = files["links.json"]
        key = tuple(p[k] for k in ("n", "layout", "offset", "shard"))
        if key not in todo or key != tuple(a["key"]) or a["samples"] != REPS:
            raise ValueError("unexpected setup")
        todo.remove(key)
        data.setdefault(key[:3], {})[key[3]] = a
    if todo:
        raise ValueError("incomplete")
    rows = {}
    count = REPS*len(SHARDS)
    for key, group in sorted(data.items()):
        n, layout, offset = key
        stats = {k:collect([group[j]["moments"][k] for j in SHARDS], count)
                 for k in group[0]["moments"]}
        if np.max(stats["broken"]["mean"][0]) > 1.e-18:
            raise ValueError("linearity failure")
        rows[f"{n}/{layout}/{offset}"] = dict(stats=stats, regular=group[0]["regular"],
                                              cells=n*n*(2 if layout == "wide" else 1))
    return dict(bits=BITS, modes=MODES.tolist(), samples=count,
                reference={str(d):reference(d/16).tolist() for d in OFFSETS}, rows=rows)


if __name__ == "__main__":
    if sys.argv[1] == "reduce":
        from rip_queue.parallel_reductions import parents
        packets, hashes = parents("capacity-links")
        evidence("readings", dict(reduce(packets), inputs=hashes))
    else:
        from . import test_links
        suite = unittest.defaultTestLoader.loadTestsFromModule(test_links)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise ValueError("local transport")
        n, layout, offset, shard = sys.argv[1:]
        evidence("links", trial(int(n), layout, int(offset), int(shard)))
    verdict("diagnostic")
