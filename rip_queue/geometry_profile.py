"""Common continuous radial boundary profile with the old event weights frozen."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import numpy as np
from . import geometry_paths as gp
from .data import sha

fm = gp.fm
rp = gp.rp
STRIDE = len(rp.SHAPES) * len(rp.LAWS)
FAMILIES = ("packet", "packet-fast", "packet-full", "fixed")
ORDERS = (16, 64, 256, 1024)


def frozen():
    t = json.loads(gp.ROOT.read_bytes())["coherent"]["all"]
    return {i % STRIDE: w for i, w in t["weights"]}


def modes(shape, order):
    z, v = gp.packet(shape, order)
    x = np.r_[np.outer([1 / gp.C, 2 / gp.C, 1.0], z / shape.radius).ravel(), 0.0]
    w = np.zeros((4, len(x)))
    w[:3, :-1] = np.kron(np.eye(3), v)
    w[3, -1] = 1.0
    return x, w


def samples(d, shape, law, rate, x, w, spin=False):
    p = rp.Profile(d, shape)
    a, phase, u = p.inputs(np.array([law]), np.array([rate]))
    travel = p.wave[int(rp.RESOLVED[law])] * (np.pi if rp.ARC[law] else 1.0)
    out = None
    defect = 0.0
    for i in range(0, len(x), 64):
        z = rp.return_delta(p.b, a, phase + x[i : i + 64, None, None, None] * travel, u)
        flux = abs(p.b + z) ** 2
        defect = max(defect, float(abs(flux.sum(axis=-1) - 1.0).max()))
        if spin:
            active = (flux * d.active).sum(axis=-1)
            if d.key == (36, 147):
                active += d.raw[1:17] - (abs(p.b) ** 2 * d.active).sum(axis=-1)
            v = d.weights @ d.raw + np.einsum(
                "j,bjs->bs", d.weights[1:17], active - d.raw[1:17]
            )
        else:
            v = p.counts(np.take_along_axis(z, p.ix[None], axis=-1), None)
            if not d.beam:
                v = v[..., 0]
                if d.e == 100:
                    v = np.column_stack((v, fm.spin.elastic(d, z)))
        add = np.einsum("fx,x...->f...", w[:, i : i + 64], v)
        out = add if out is None else out + add
    if not defect < 1e-8:
        raise ArithmeticError("Unbalanced response")
    return out, defect


def compute(task):
    index, order = task
    i, law = divmod(index, len(rp.LAWS))
    path = fm.paths / f"{i:03d}.npz"
    with np.load(path, allow_pickle=False) as rec:
        rate = rec["rate"][law]
        ref = rec["angular"][law]
        if json.loads(str(rec["inputs"])) != fm.spin.reference:
            raise ValueError("Different strengths")
    shape = rp.SHAPES[i]
    x, w = modes(shape, order)
    defect = 0.0

    def get(d, spin=False):
        nonlocal defect
        v, err = samples(d, shape, law, rate, x, w, spin)
        defect = max(defect, err)
        return v

    nominal = {k: get(d) for k, d in fm.targets.items()}
    a = []
    for j, n in enumerate(fm.BOTH):
        c = nominal[n, 54.4]
        np.testing.assert_allclose(c[-1], ref[j], atol=2e-9, rtol=0.0)
        a.append(
            np.stack(
                [
                    c,
                    *[
                        fm.rb.fold(get(fm.offsets[n, -h]), c, get(fm.offsets[n, h]))
                        for h in fm.WIDTHS
                    ],
                ],
                axis=1,
            )
        )
    pairs = np.stack([get(fm.spin.targets[k], True) for k in fm.spin.KEYS], axis=1)
    return dict(
        index=index,
        order=order,
        fit=sha(path),
        defect=defect,
        angular=np.stack(a, axis=2),
        other=np.concatenate([v for (n, e), v in nominal.items() if e != 54.4], axis=1),
        pairs=pairs,
    )


def stamp(folder, extra):
    d = fm.stamp(folder, extra)
    d.update({p.name: sha(p) for p in (gp.ROOT, Path(__file__), Path(gp.__file__))})
    return d


def study(folder, extra, nodes, out, workers):
    out.mkdir(exist_ok=True, parents=True)
    inputs = stamp(folder, extra)
    todo = []
    for k in ORDERS:
        for i in frozen():
            p = out / f"{k}-{i}.npz"
            if not p.exists():
                todo.append((i, k))
            else:
                with np.load(p, allow_pickle=False) as rec:
                    if json.loads(str(rec["inputs"])) != inputs or str(
                        rec["fit"]
                    ) != sha(nodes / f"{i//192:03d}.npz"):
                        raise ValueError("Stale result")
    with ProcessPoolExecutor(
        solver_workers(workers), initializer=fm.init, initargs=(folder, extra, nodes)
    ) as pool:
        for j, t in enumerate(pool.map(compute, todo), 1):
            p = out / f"{t['order']}-{t['index']}.npz"
            tmp = p.with_suffix(".tmp.npz")
            np.savez_compressed(tmp, inputs=json.dumps(inputs), **t)
            tmp.replace(p)
            print(j, len(todo), p.name, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "nodes", "out"):
        parser.add_argument(k, type=Path)
    parser.add_argument("workers", type=int)
    study(**vars(parser.parse_args()))
