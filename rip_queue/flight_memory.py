"""Finite lifetime of phase memory and path-length variation in open hydrogen exits."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from . import resolved_beam as rb
from . import resolved_spin as spin
from .data import sha

rp = rb.rp
ds = rp.ds
TIMES = (8192, 2048, 512, 128)
SPREAD = (1 / 4096, 1 / 1024, 1 / 256)
FAMILIES = (
    "coherent",
    *[f"time-{t}" for t in TIMES],
    *[f"length-{int(1/x)}" for x in SPREAD],
)
WIDTHS = (0.01, 0.025, 0.05, 0.1)
BOTH = (34, 36)


def flight(b, a, phi, u, q):
    """Solve the closed coherent part and count the two orthogonal release records."""
    if (
        np.any((a < 0) | (a > 1))
        or np.any((q < 0) | (q > 1))
        or not np.isfinite(q).all()
    ):
        raise ValueError("Invalid memory or prompt factor")
    if np.all(q == 1):
        v = rp.return_delta(b, a, phi, u)
        return v, np.zeros_like(v.real)
    r = (1 - a) / (1 + a)
    t = 2 * np.sqrt(a) / (1 + a)
    d = q * np.exp(1j * phi)
    z = d * d
    den = np.where((q == 1) & (a == 0), 1.0, 1 - r * z)
    v = d * u
    h = 1 + 2 * (r * v * v / den).sum(axis=-1, keepdims=True)
    dot = (v * t * b / den).sum(axis=-1, keepdims=True) / h
    out = (t * b - 2 * r * v * dot) / den
    far = d * out - 2 * u * dot
    delta = -2 * a / (1 + a) * b - t * d * far
    release = (1 - q * q) * (abs(out) ** 2 + abs(far) ** 2)
    return delta, release


def speed(p):
    return p / np.sqrt(1 + (p / ds.es.C) ** 2)


def evaluate(d, i, ids, rate, kind):
    shape = rp.SHAPES[i]
    p = rp.Profile(d, shape)
    a, phi, u = p.inputs(ids, rate)
    length = shape.radius * np.where(rp.ARC[ids], np.pi, 1.0)[:, None, None, None]
    # The control changes only the phase. Each row still has its own travel time.
    v = speed(p.wave[1] / shape.radius)
    delay = length / np.where(v == 0, 1.0, v)
    travel = length * p.wave[rp.RESOLVED[ids].astype(int)] / shape.radius
    if kind == "angle":
        p.power = abs(p.u) ** 2
        p.cross = p.u[:, :, 2] * p.u[:, :, 1].conj()
    elif kind == "spin":
        bare = (abs(p.b) ** 2 * d.active).sum(axis=-1)
        diff = d.raw[1:17] - bare
        if d.key == (36, 147):
            np.testing.assert_allclose(
                abs(diff).max(), 6.624260945e-8, atol=1e-12, rtol=0.0
            )
        elif abs(diff).max() > 1e-8:
            raise ValueError("Unexpected baseline")
    else:
        raise ValueError(kind)
    defect = 0.0

    def detect(change, var=None):
        nonlocal defect
        flux = abs(p.b + change) ** 2
        if var is not None:
            flux += var
        err = abs(flux.sum(axis=-1) - 1).max()
        if not err < 1e-8:
            raise ArithmeticError(f"Flux defect {err}")
        defect = max(defect, err)
        if kind == "spin":
            active = (flux * d.active).sum(axis=-1)
            if d.key == (36, 147):
                active += diff
            pair = d.weights @ d.raw + np.einsum(
                "j,bjs->bs", d.weights[1:17], active - d.raw[1:17]
            )
            spin.asymmetry(pair)
            return pair

        def select(w):
            return np.take_along_axis(w, p.ix[None], axis=-1)

        c = p.counts(select(change), None if var is None else select(var))
        if d.beam:
            return c
        y = c[:, :, 0]
        if d.e != 100:
            return y
        z = spin.elastic(d, change)
        if var is not None:
            # One independent record per J, spin and outgoing channel.
            col = np.array(
                [
                    dict(d.mapping[j])[p.ix[h, 0, 0]][:, 0, :]
                    for h, j in enumerate(d.packets)
                ]
            )
            idx = np.array(
                [
                    np.flatnonzero(
                        (w["labels"] == (w["visible"][0], j)).all(axis=1)
                    ).item()
                    for j, w in d.packets.items()
                ]
            )
            powers = np.take_along_axis(var, idx[None, :, None, None], axis=-1)[..., 0]
            base = np.einsum("bjs,jas,s->ba", powers, abs(col) ** 2, ds.WEIGHT)
            z += (base * d.d.speed[:, 1] * d.d.speed[:, 0])[:, d.d.ix[0][25:]]
        return np.column_stack((y, z))

    data = [detect(rp.return_delta(p.b, a, phi, u))]
    for lifetime in TIMES:
        data.append(detect(*flight(p.b, a, phi, u, np.exp(-delay / (2 * lifetime)))))
    for size in SPREAD:
        # A symmetric, bounded distribution of lengths shared by every J and spin.
        side = [
            detect(rp.return_delta(p.b, a, phi + x * travel, u)) for x in (-size, size)
        ]
        data.append((side[0] + 2 * data[0] + side[1]) / 4)
    return np.stack(data), defect


def stamp(folder, extra):
    d = {**rb.stamp(folder, extra), **spin.stamp(folder, extra)}
    d[Path(__file__).name] = sha(__file__)
    for n in BOTH:
        for e in (54.3, 54.5):
            for j in rb.ks.pool.WIDE:
                p = extra / ds.sw.ar.a.name(n, e, j)
                d[p.name] = sha(p)
            base = ds.sw.LOCAL.parent / "beam" / f"n{n}-r40"
            d[f"raw-{n}-{e:g}"] = [sha(base / f"{e:g}-{j}.json") for j in range(113)]
    return d


def init(folder, extra, nodes):
    global targets, offsets, paths
    paths = nodes
    spin.init(folder, extra, nodes)
    for k in spin.KEYS:
        spin.targets[k].key = k
    targets = rp.kp.dt.Survey(folder, extra).beams
    offsets = {
        (n, u): rb.ks.Offset(extra, n, round(54.4 + u, 3))
        for n in BOTH
        for h in WIDTHS
        for u in (-h, h)
    }


def run(i):
    path = paths / f"{i:03d}.npz"
    with np.load(path, allow_pickle=False) as rec:
        if int(rec["index"]) != i or json.loads(str(rec["inputs"])) != spin.reference:
            raise ValueError("Stale fit")
        rate = rec["rate"]
        ids = np.flatnonzero(rate > 0)
        if i == 0:
            ids = np.union1d(ids, np.flatnonzero(rate == 0)[:1])
        center = rec["angular"][ids]
        ctrl = rec["other"][ids]
    if not len(ids):
        return dict(ids=ids, fit=sha(path))
    defect = 0.0

    def get(d, kind="angle"):
        nonlocal defect
        blocks = []
        for start in range(0, len(ids), 32):
            k = ids[start : start + 32]
            z, err = evaluate(d, i, k, rate[k], kind)
            blocks.append(z)
            defect = max(defect, err)
        return np.concatenate(blocks, axis=1)

    nominal = {k: get(d) for k, d in targets.items()}
    old = np.concatenate(
        [
            t[0, :, : ds.et.search.SIZES[e]]
            for (n, e), t in nominal.items()
            if e != 54.4
        ],
        axis=1,
    )
    np.testing.assert_allclose(old, ctrl, atol=2e-9, rtol=0.0)
    arms = []
    for j, n in enumerate(BOTH):
        a = nominal[n, 54.4]
        np.testing.assert_allclose(a[0], center[:, j], atol=2e-9, rtol=0.0)
        arms.append(
            np.stack(
                [
                    a,
                    *[
                        rb.fold(get(offsets[n, -h]), a, get(offsets[n, h]))
                        for h in WIDTHS
                    ],
                ],
                axis=2,
            )
        )
    other = np.concatenate([t for (n, e), t in nominal.items() if e != 54.4], axis=2)
    pairs = np.stack([get(spin.targets[k], "spin") for k in spin.KEYS], axis=2)
    result = dict(
        angular=np.stack(arms, axis=3), other=other, pairs=pairs, defect=defect
    )
    if not all(np.isfinite(v).all() for v in result.values()):
        raise ArithmeticError("Invalid readout")
    return dict(ids=ids, rate=rate[ids], fit=sha(path), **result)


def study(folder, extra, nodes, output, workers, shards):
    inputs = stamp(folder, extra)
    if len(set(shards)) != len(shards) or not set(shards) <= set(range(16)):
        raise ValueError("Invalid shards")
    output.mkdir(exist_ok=True, parents=True)
    pending = []
    for i in range(len(rp.SHAPES)):
        if i % 16 not in shards:
            continue
        path = output / f"{i:03d}.npz"
        if path.exists():
            with np.load(path, allow_pickle=False) as rec:
                if (
                    int(rec["index"]) != i
                    or json.loads(str(rec["inputs"])) != inputs
                    or str(rec["fit"]) != sha(nodes / path.name)
                ):
                    raise ValueError("Stale file")
        else:
            pending.append(i)
    with ProcessPoolExecutor(
        solver_workers(workers), initializer=init, initargs=(folder, extra, nodes)
    ) as pool:
        for j, (i, result) in enumerate(
            zip(pending, pool.map(run, pending), strict=True), 1
        ):
            path = output / f"{i:03d}.npz"
            tmp = path.with_suffix(".tmp.npz")
            np.savez_compressed(tmp, index=i, inputs=json.dumps(inputs), **result)
            tmp.replace(path)
            if j % 5 == 0:
                print(j, len(pending), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "nodes", "output"):
        parser.add_argument(k, type=Path)
    parser.add_argument("workers", type=int)
    parser.add_argument("shards", type=int, nargs="+")
    study(**vars(parser.parse_args()))
