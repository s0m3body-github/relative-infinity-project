"""Two bounded messages at a crossing. Can integer reversibility preserve the signal?"""
from itertools import product
import sys
import unittest

import numpy as np
from rip_queue.science import evidence, verdict
from .links import mesh, ramp, MODES, LAYOUTS, OFFSETS, moments, collect

SIZES = (64, 128, 256, 512)
SHARDS = tuple(range(8))
REPS = 32
RULES = ("reference", "rounded", "right", "left", "alternate")
BITS = (8, 10, 12, 16, 20, 24)
SCALE = np.exp2(BITS)[:, None, None]


def incoming(u, v, d):
    # Axes are sample, edge, rule, fractional bits, mass and preparation A,B,A-B.
    r, l = ramp(v, d), ramp(u, d)
    right = (r[:, :-1]+r[:, 1:])*np.sqrt(np.diff(v, axis=1))/2
    left = 2*np.diff(l, axis=1)/np.sqrt(np.diff(u, axis=1))
    def encode(x):
        a = np.broadcast_to(x[:, :, None, None],
                            x.shape[:2]+(len(RULES), len(BITS), 3, 3)).copy()
        a[:, :, 1:] = np.rint(a[:, :, 1:]*SCALE)/SCALE
        return a
    return (encode(right[:, :, None, None]*np.ones((3, 1))*[1., 0., 1.]),
            encode(left[:, :, None, None]/MODES[:, None]*[0., 1., -1.]))


def step(x, y, t, parity):
    c = (1-t*t)/(1+t*t)
    s = 2*t/(1+t*t)
    a, b = np.empty_like(x), np.empty_like(y)
    def rounded(z):
        return np.rint(z*SCALE)/SCALE
    for j in (0, 1):
        p, q = x[:, :, j], y[:, :, j]
        r, l = c*p+s*q, c*q-s*p
        a[:, :, j], b[:, :, j] = (r, l) if j == 0 else (rounded(r), rounded(l))
    for j in (2, 3, 4):
        p, q = x[:, :, j], y[:, :, j]
        if j == 2 or (j == 4 and parity == 0):
            p = p+rounded(t*q)
            q = q-rounded(s*p)
            p = p+rounded(t*q)
        else:
            q = q-rounded(t*p)
            p = p+rounded(s*q)
            q = q-rounded(t*p)
        a[:, :, j], b[:, :, j] = p, q
    return a, b


def run(u, v, a, b, inverse=False):
    x, y = a.copy(), b.copy()
    du, dv = np.diff(u, axis=1), np.diff(v, axis=1)
    nu, nv = du.shape[1], dv.shape[1]
    diagonals = range(nu+nv-1)
    for k in reversed(diagonals) if inverse else diagonals:
        i = np.arange(max(0, k-nv+1), min(nu, k+1))
        j = k-i
        t = np.sqrt(du[:, i]*dv[:, j])[:, :, None, None, None]*MODES[:, None]/4
        x[:, j], y[:, i] = step(x[:, j], y[:, i], -t if inverse else t, k%2)
    return x, y


def energy(x, y):
    return (x*x).sum(axis=1)+(y*y).sum(axis=1)


def experiment(u, v, d):
    a, b = incoming(u, v, d)
    x, y = run(u, v, a, b)
    back, other = run(u, v, x, y, True)
    e = energy(a, b)
    if np.min(e) <= 0 or not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError("invalid signal")
    drift = energy(x, y)/e-1
    rewind = energy(a-back, b-other)/e
    if np.max(abs(drift[:, 0])) > 1.e-10 or np.max(rewind[:, 2:]) != 0:
        raise ValueError("flux or round trip")
    deviation = energy(x-x[:, :, :1], y-y[:, :, :1])/e[:, :1]
    def broken(p):
        return p[..., 0]-p[..., 1]-p[..., 2]
    defect = energy(broken(x), broken(y))/e[..., 2]
    # The last 1/16 of the outgoing u=1 edge. Average the field, or its
    # square, with interval weights. Compare with the same unrounded mesh.
    start = 15*(v.shape[1]-1)//16
    stride = np.sqrt(np.diff(v, axis=1)[:, start:])[:, :, None, None, None]
    r = x[:, start:, ..., 2]
    signed = 16*(r*stride).sum(axis=1)
    power = 16*(r*r).sum(axis=1)
    return dict(flux=drift[..., 2], abs_flux=abs(drift[..., 2]), rewind=rewind.max(axis=-1),
                signal_error=deviation.max(axis=-1), broken=defect,
                signed=signed, coherent=signed**2, power=power,
                power_bias=power-power[:, :1], coherent_bias=signed**2-signed[:, :1]**2)


def trial(n, layout, offset, shard):
    batches = []
    for i in range(0, REPS, 8):
        seeds = [[12431, n, shard, j] for j in range(i, i+8)]
        batches.append(experiment(*mesh(n, layout, seeds), offset/16))
    return dict(key=[n, layout, offset, shard], samples=REPS,
                moments={k:moments(np.concatenate([a[k] for a in batches])) for k in batches[0]})


def reduce(packets):
    todo = set(product(SIZES, LAYOUTS, OFFSETS, SHARDS))
    data = {}
    for p, files in packets:
        a = files["integer.json"]
        key = tuple(p[k] for k in ("n", "layout", "offset", "shard"))
        if key not in todo or key != tuple(a["key"]) or a["samples"] != REPS:
            raise ValueError("unexpected setup")
        todo.remove(key)
        data.setdefault(key[:3], {})[key[3]] = a
    if todo:
        raise ValueError("incomplete")
    rows = {}
    count = REPS*len(SHARDS)
    peaks = {}
    for key, group in sorted(data.items()):
        n, layout, offset = key
        stats = {k:collect([group[j]["moments"][k] for j in SHARDS], count)
                 for k in group[0]["moments"]}
        if np.max(stats["rewind"]["mean"][2:]) != 0:
            raise ValueError("failed inverse")
        for name in ("signal_error", "abs_flux", "broken", "rewind", "power_bias", "coherent_bias"):
            for_n = peaks.setdefault(str(n), {})
            worst = np.max(abs(np.asarray(stats[name]["mean"])), axis=-1)
            for_n[name] = np.maximum(worst, for_n.get(name, 0.)).tolist()
        rows[f"{n}/{layout}/{offset}"] = stats
    return dict(bits=BITS, rules=RULES, modes=MODES.tolist(), samples=count,
                worst_by_resolution=peaks, rows=rows)


if __name__ == "__main__":
    if sys.argv[1] == "reduce":
        from rip_queue.parallel_reductions import parents
        packets, hashes = parents("capacity-integer")
        evidence("readings", dict(reduce(packets), inputs=hashes))
    else:
        from . import test_integer
        suite = unittest.defaultTestLoader.loadTestsFromModule(test_integer)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise ValueError("integer transport")
        n, layout, offset, shard = sys.argv[1:]
        evidence("integer", trial(int(n), layout, int(offset), int(shard)))
    verdict("diagnostic")
