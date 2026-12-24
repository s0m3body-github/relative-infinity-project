"""Two bounded ray messages. Low bits are carried but inaccessible to the donor."""
from itertools import product
import sys
import unittest

import numpy as np
from rip_queue.science import evidence, verdict
from .integer import mesh, MODES, LAYOUTS, OFFSETS, energy, moments, collect, ramp

BASE = dict(name="carry", sizes=(64, 128, 256, 512), layouts=LAYOUTS, offsets=OFFSETS,
            bits=(8, 12, 16, 20, 24), shards=8, reps=32, seed=12431,
            rules=(("reference", 0), ("rounded", 0), ("left", 0), ("left", 2),
                   ("left", 4), ("right", 0), ("right", 2), ("right", 4),
                   ("alternate", 0), ("alternate", 4)))


def visible(q, group):
    # The carried residue is implicit in this single signed word. Use even ties.
    return np.rint(q/group)*group


def wrap(q, limit):
    return (q+limit) % (2*limit)-limit


def kick(q, coefficient, group):
    return np.rint(coefficient*visible(q, group))


def shear(x, y, t, s, group, right, limit, ratio=1., rounding=kick):
    # P receives the two outer kicks. Swap and change sign for L-first.
    p, q = np.where(right, x, y), np.where(right, y, x)
    a = np.where(right, ratio, -1./ratio)
    t, s = t*a, s/a
    count = 0
    def advance(z):
        nonlocal count
        bad = (z >= limit) | (z < -limit)
        if bad.any():
            count = count+bad
            z = wrap(z, limit)
        return z
    p = advance(p+rounding(q, t, group))
    q = advance(q-rounding(p, s, group))
    p = advance(p+rounding(q, t, group))
    return np.where(right, p, q), np.where(right, q, p), count


def scales(cfg):
    # Physical -> stored integer units. Four high bits include the sign.
    scale = np.exp2(cfg["bits"])[None, None, None, :, None, None]
    group = np.exp2([r[1] for r in cfg["rules"]])[None, None, :, None, None, None]
    return scale, group


def inputs(u, v, d, cfg):
    scale, _ = scales(cfg)
    r, l = ramp(v, d), ramp(u, d)
    right = (r[:, :-1]+r[:, 1:])*np.sqrt(np.diff(v, axis=1))/2
    left = 2*np.diff(l, axis=1)/np.sqrt(np.diff(u, axis=1))
    def encode(x, units):
        a = np.broadcast_to(x[:, :, None, None],
             x.shape[:2]+(len(cfg["rules"]), len(cfg["bits"]), len(MODES), 3)).copy()
        a[:, :, 1:] = np.rint(a[:, :, 1:]*scale*units)
        if (abs(a[:, :, 1:]) >= 8*scale*cfg.get("range", 1.)).any():
            raise ValueError("incident range")
        return a
    ur, ul = cfg.get("units", (1., 1.))
    return (encode(right[:, :, None, None]*np.ones((3, 1))*[1., 0., 1.], ur),
            encode(left[:, :, None, None]/MODES[:, None]*[0., 1., -1.], ul))


def coefficients(u, v, cfg):
    return np.diff(u, axis=1), np.diff(v, axis=1)


def run(u, v, a, b, cfg, inverse=False):
    x, y = a.copy(), b.copy()
    du, dv = cfg.get("lengths", coefficients)(u, v, cfg)
    nu, nv = du.shape[1], dv.shape[1]
    scale, group = scales(cfg)
    span = cfg.get("range", 1.)
    limit = 8*scale
    bounds = limit if np.isscalar(span) else limit*span[:, :, 1:]
    orders = [np.array([name.startswith("right") or (name == "alternate" and parity == 0)
                        for name, g in cfg["rules"][2:]])[None, None, :, None, None, None]
              for parity in [0, 1]]
    counts = np.zeros((len(u), len(cfg["rules"]), len(cfg["bits"]), len(MODES)))
    gate = cfg.get("gate")
    for k in (range(nu+nv-2, -1, -1) if inverse else range(nu+nv-1)):
        i = np.arange(max(0, k-nv+1), min(nu, k+1))
        j = k-i
        t = np.sqrt(du[:, i]*dv[:, j])[:, :, None, None, None, None]*MODES[:, None]/4
        if inverse:
            t = -t
        c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        p, q = x[:, j], y[:, i]
        for slot in (0, 1):
            sl = slice(slot, slot+1)
            r, l = p[:, :, sl], q[:, :, sl]
            f, h = c*r+s*l, c*l-s*r
            if slot:
                f, h = np.rint(f), np.rint(h)
                for z in (f, h):
                    bad = (z >= limit) | (z < -limit)
                    if bad.any():
                        counts[:, sl] += bad.sum(axis=(1, 5))
                        z[:] = wrap(z, limit)
            x[:, j, sl], y[:, i, sl] = f, h
        args = (p[:, :, 2:], q[:, :, 2:], t, s, group[:, :, 2:], orders[k%2], bounds)
        if gate is None:
            f, h, count = shear(*args)
        else:
            f, h, count = gate(args, i, j, cfg)
        if not np.isscalar(count):
            counts[:, 2:] += count.sum(axis=(1, 5))
        x[:, j, 2:], y[:, i, 2:] = f, h
    return x, y, counts


def experiment(u, v, d, cfg):
    if "setup" in cfg:
        cfg = cfg["setup"](u, v, cfg)
    scale, group = scales(cfg)
    a, b = inputs(u, v, d, cfg)
    x, y, wraps = run(u, v, a, b, cfg)
    back, other, _ = run(u, v, x, y, cfg, True)
    if not (np.array_equal(a[:, :, 2:], back[:, :, 2:]) and
            np.array_equal(b[:, :, 2:], other[:, :, 2:])):
        raise ValueError("inexact reverse")
    def decode(p, units, high=False):
        z = p.copy()
        q = z[:, :, 1:]
        if high:
            q[:] = visible(q, group[:, :, 1:])
        q /= scale*units
        return z
    ur, ul = cfg.get("units", (1., 1.))
    va, vb = decode(x, ur, True), decode(y, ul, True)
    x, y, a, b, back, other = map(decode, (x, y, a, b, back, other), (ur, ul)*3)
    e = energy(a, b)
    if e.min() <= 0 or not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError("invalid signal")
    drift = energy(x, y)/e-1
    if np.max(abs(drift[:, 0])) > 1.e-10:
        raise ValueError("floating flux")
    def error(p, q):
        return (energy(p-x[:, :, :1], q-y[:, :, :1])/e[:, :1]).max(axis=-1)
    def defect(p):
        return p[..., 0]-p[..., 1]-p[..., 2]
    first = 15*(v.shape[1]-1)//16
    stride = np.sqrt(np.diff(v, axis=1)[:, first:])[:, :, None, None, None]
    r = va[:, first:, ..., 2]
    signed = 16*(r*stride).sum(axis=1)
    power = 16*(r*r).sum(axis=1)
    return dict(signal_error=error(x, y), visible_error=error(va, vb),
                hidden=(energy(x-va, y-vb)/e).max(axis=-1),
                flux=drift[..., 2], abs_flux=abs(drift[..., 2]),
                visible_flux=(energy(va, vb)/e-1)[..., 2],
                rewind=(energy(a-back, b-other)/e).max(axis=-1),
                broken=energy(defect(x), defect(y))/e[..., 2],
                visible_broken=energy(defect(va), defect(vb))/e[..., 2],
                activity=(energy(x-a, y-b)/e).max(axis=-1),
                wraps=wraps, signed=signed, coherent=signed**2, power=power,
                power_bias=power-power[:, :1], coherent_bias=signed**2-signed[:, :1]**2)

def trial(n, layout, offset, shard, cfg):
    batch = []
    for i in range(0, cfg["reps"], 4):
        seeds = [[cfg["seed"], n, shard, j] for j in range(i, i+4)]
        u, v = mesh(n, layout, seeds)
        batch.append(experiment(u, v, offset/16, dict(cfg, seeds=seeds)))
    stats = {k:np.concatenate([r[k] for r in batch]) for k in batch[0]}
    # Compare each rule to full-word left-first on each individual mesh.
    for key in ("visible_error", "abs_flux", "visible_broken"):
        z = stats[key]
        stats[key+"_delta"] = z-z[:, 2:3]
    return dict(key=[n, layout, offset, shard], samples=cfg["reps"],
                moments={k:moments(z) for k, z in stats.items()})


def reduce(packets, cfg):
    shards = range(cfg["shards"])
    todo = set(product(cfg["sizes"], cfg["layouts"], cfg["offsets"], shards))
    data = {}
    for p, files in packets:
        a = files["carry.json"]
        key = tuple(p[k] for k in ("n", "layout", "offset", "shard"))
        if key not in todo or key != tuple(a["key"]) or a["samples"] != cfg["reps"]:
            raise ValueError("unexpected setup")
        todo.remove(key)
        data.setdefault(key[:3], {})[key[3]] = a
    if todo:
        raise ValueError("incomplete")
    rows, peaks = {}, {}
    count = cfg["reps"]*len(shards)
    for (n, layout, offset), group in sorted(data.items()):
        stats = {k:collect([group[j]["moments"][k] for j in shards], count)
                 for k in group[0]["moments"]}
        if np.max(stats["rewind"]["mean"][2:]) != 0:
            raise ValueError("inverse")
        for key in ("signal_error", "visible_error", "abs_flux", "visible_flux", "broken",
                    "visible_broken", "power_bias", "coherent_bias", "rewind", "wraps", "hidden"):
            high = peaks.setdefault(str(n), {})
            worst = np.max(abs(np.asarray(stats[key]["mean"])), axis=-1)
            high[key] = np.maximum(worst, high.get(key, 0.)).tolist()
        rows[f"{n}/{layout}/{offset}"] = stats
    return dict(bits=cfg["bits"], rules=cfg["rules"], samples=count,
                modes=MODES.tolist(), peaks=peaks, rows=rows)


def main(cfg, tests):
    if sys.argv[1] == "reduce":
        from rip_queue.parallel_reductions import parents
        packets, hashes = parents("capacity-"+cfg["name"])
        evidence("readings", dict(reduce(packets, cfg), inputs=hashes))
    else:
        suite = unittest.defaultTestLoader.loadTestsFromModule(tests)
        if not unittest.TextTestRunner().run(suite).wasSuccessful():
            raise ValueError("field checks")
        n, layout, offset, shard = sys.argv[1:]
        evidence("carry", trial(int(n), layout, int(offset), int(shard), cfg))
    verdict("diagnostic")


if __name__ == "__main__":
    from . import test_carry
    main(BASE, test_carry)
