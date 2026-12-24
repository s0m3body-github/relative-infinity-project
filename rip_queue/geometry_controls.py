"""Reinstate 100 and 50 eV, the two spin reductions, and the 12 orbital control."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import numpy as np
from . import geometry_price as pr
from .data import sha

gp = pr.gp
fm = gp.fm
fs = pr.ft.fs
rp = gp.rp


def columns():
    return [t for t in fs.labels() if t[0] != 54 and fs.control(t)] + fs.spin_labels()


def select(other, pairs):
    idx = [i for i, t in enumerate(fs.labels()) if t[0] != 54 and fs.control(t)]
    z = other[..., idx]
    return np.concatenate(
        [np.stack((z, np.ones_like(z)), axis=-1), fs.table(pairs)], axis=-2
    )


def stamp(folder, extra):
    return {
        **fm.stamp(folder, extra),
        **{
            p.name: sha(p)
            for p in (Path(__file__), Path(gp.__file__), Path(fs.__file__))
        },
    }


def evaluate(d, shape, laws, rates, x, w, spin=False):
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
        change = rp.return_delta(p.b, a[s, None], y, u[s, None]).reshape(-1, *p.b.shape)
        flux = abs(p.b + change) ** 2
        defect = max(defect, float(np.max(abs(flux.sum(axis=-1) - 1))))
        if spin:
            active = (flux * d.active).sum(axis=-1)
            if d.key == (36, 147):
                active += d.raw[1:17] - (abs(p.b) ** 2 * d.active).sum(axis=-1)
            v = d.weights @ d.raw + np.einsum(
                "j,bjs->bs", d.weights[1:17], active - d.raw[1:17]
            )
            fm.spin.asymmetry(v)
        else:
            v = p.counts(np.take_along_axis(change, p.ix[None], axis=-1), None)[..., 0]
            if d.e == 100:
                v = np.column_stack((v, fm.spin.elastic(d, change)))
        results.append(
            np.einsum("fx,bxc->fbc", w, v.reshape(len(y), len(x), -1), optimize=True)
        )
    if not defect < 1e-8:
        raise ArithmeticError("Unbalanced exits")
    return np.concatenate(results, axis=1), defect


def run(job):
    i, out, inputs, old = job
    path = fm.paths / f"{i:03d}.npz"
    final = out / path.name
    fit = sha(path)
    if final.exists():
        with np.load(final, allow_pickle=False) as rec:
            if (
                int(rec["index"]) != i
                or str(rec["fit"]) != fit
                or json.loads(str(rec["inputs"])) != inputs
            ):
                raise ValueError("Stale controls")
        return
    with np.load(path, allow_pickle=False) as rec:
        if (
            int(rec["index"]) != i
            or json.loads(str(rec["inputs"])) != fm.spin.reference
        ):
            raise ValueError("Stale strengths")
        rates = rec["rate"]
        laws = np.flatnonzero(rates > 0)
        if i == 0:
            laws = np.union1d(laws, np.flatnonzero(rates == 0)[:1])
    worst = replay = 0.0
    result = {}
    if len(laws):
        shape = rp.SHAPES[i]
        x, w = gp.plan(shape)

        def get(d, spin=False):
            nonlocal worst
            v, err = evaluate(d, shape, laws, rates[laws], x, w, spin)
            worst = max(worst, err)
            return v

        other = np.concatenate(
            [get(fm.targets[k]) for k in fs.km.OLD if k[1] != 54], axis=2
        )
        idx = [
            j
            for j, t in enumerate(t for t in fs.labels() if t[0] != 54)
            if fs.control(t)
        ]
        z = other[..., idx]
        pairs = np.stack([get(fm.spin.targets[k], True) for k in fm.spin.KEYS], axis=2)
        y = np.concatenate(
            (np.stack((z, np.ones_like(z)), axis=-1), fs.table(pairs)), axis=2
        )
        if not np.isfinite(y).all() or np.min(y[..., 1]) <= 0:
            raise ValueError("Invalid controls")
        with np.load(old / path.name, allow_pickle=False) as ref:
            np.testing.assert_array_equal(laws, ref["ids"])
            if str(ref["fit"]) != fit:
                raise ValueError("Old rates changed")
            base = select(ref["other"][[0, 7]], ref["pairs"][[0, 7]])
        np.testing.assert_allclose(y[:2], base, rtol=0.0, atol=2e-8)
        replay = abs(y[:2] - base).max()
        result["counts"] = y
    tmp = final.with_suffix(".tmp.npz")
    np.savez(
        tmp,
        index=i,
        inputs=json.dumps(inputs),
        ids=laws,
        fit=fit,
        defect=worst,
        replay=replay,
        **result,
    )
    tmp.replace(final)


def study(folder, extra, nodes, old, out, workers):
    out.mkdir(exist_ok=True, parents=True)
    inputs = stamp(folder, extra)
    jobs = [(i, out, inputs, old) for i in range(len(rp.SHAPES))]
    with ProcessPoolExecutor(
        solver_workers(workers), initializer=fm.init, initargs=(folder, extra, nodes)
    ) as pool:
        for i, _ in enumerate(pool.map(run, jobs), 1):
            if i % 10 == 0:
                print(i, len(jobs), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "nodes", "old", "out"):
        parser.add_argument(k, type=Path)
    parser.add_argument("workers", type=int)
    study(**vars(parser.parse_args()))
