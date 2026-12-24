"""One common continuum energy coordinate across all sectors and both spins."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
import numpy as np
from . import coherence_rule as cr
from . import transit_library as lib
from .data import sha, save

tp = lib.tp
ts = lib.ts
fm = tp.fm
lo = lib.lo
cols = lib.cols


def names():
    return [
        f"{k}-{mode}" for k in ("fixed", *cr.SCALES) for mode in ("shared", "renewed")
    ]


def stamp(folder, extra, beam, order):
    sources = ts.stamp(folder, extra, beam)
    for module in (cr, cr.spec, lib, lo, lib.r):
        sources[Path(module.__file__).name] = sha(module.__file__)
    for n in fm.BOTH:
        for e in (16.5, 30):
            for j in range(1, 17):
                p = (
                    folder if j in lo.p.fa.ar.laws.SECTORS else extra
                ) / lo.p.fa.ar.a.name(n, e, j)
                sources[p.name] = sha(p)
    return dict(
        code=sha(__file__),
        order=order,
        sources=sources,
        names=names(),
        scales=cr.SCALES,
    )


def calculate(i, laws, rates, order):
    shape = tp.rp.SHAPES[i]
    x, w = tp.gp.plan(shape)
    w = w[list(ts.FAMILIES)]
    use = w.sum(axis=0) > 0
    worst = 0.0

    def get(d, spin=False):
        nonlocal worst
        y, e = cr.evaluate(
            d,
            shape,
            laws,
            rates,
            x[use],
            w[:, use],
            [0.0, *cr.SCALES.values()],
            order,
            spin,
        )
        worst = max(e, worst)
        return y

    nom = {k: get(d) for k, d in fm.targets.items()}
    off = {k: get(d) for k, d in fm.offsets.items()}
    test = {k: get(d) for k, d in tp.fresh.items()}
    pairs = np.stack([get(fm.spin.targets[k], True) for k in fm.spin.KEYS], axis=-2)
    v, a, other = tp.panel(nom, off, test, pairs)
    low = [get(d)[..., pick, :] for d, pick in lib.early]
    return np.concatenate([v, *low], axis=3), worst


def run(arg):
    i, laws, order, signature, out = arg
    path = fm.paths / f"{i:03d}.npz"
    final = out / path.name
    if final.exists():
        with np.load(final, allow_pickle=False) as rec:
            if (
                str(rec["signature"]) != signature
                or str(rec["fit"]) != sha(path)
                or not np.array_equal(rec["laws"], laws)
            ):
                raise ValueError("Stale sweep")
        return
    with np.load(path, allow_pickle=False) as rec:
        if (
            int(rec["index"]) != i
            or json.loads(str(rec["inputs"])) != fm.spin.reference
        ):
            raise ValueError("Changed fit")
        rates = rec["rate"][laws]
    value, worst = calculate(i, laws, rates, order)
    if (
        value.shape != (8, 5, len(laws), 910, 2)
        or not np.isfinite(value).all()
        or np.min(value[..., 1]) <= 0
    ):
        raise ArithmeticError("Invalid detector")
    np.testing.assert_allclose(value[0], value[1], rtol=2e-8, atol=2e-9)
    tmp = final.with_suffix(".tmp.npz")
    np.savez(
        tmp,
        index=i,
        signature=signature,
        fit=sha(path),
        laws=laws,
        data=value,
        defect=worst,
    )
    tmp.replace(final)


def digest(t):
    return hashlib.sha256(json.dumps(t, sort_keys=True).encode()).hexdigest()


def study(folder, extra, source, beam, out, workers, orders, limit):
    for order in orders:
        dest = out / str(order)
        dest.mkdir(exist_ok=True, parents=True)
        record = stamp(folder, extra, beam, order)
        signature = digest(record)
        save(dest / "meta.json", record)
        jobs = [
            (i, laws, order, signature, dest) for i, laws, _, _ in ts.jobs({}, dest)
        ][:limit]
        with ProcessPoolExecutor(
            solver_workers(workers),
            initializer=lib.initialize,
            initargs=(folder, extra, source, beam),
        ) as pool:
            for n, _ in enumerate(pool.map(run, jobs), 1):
                print(order, n, len(jobs), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "source", "beam", "out"):
        p.add_argument(k, type=Path)
    p.add_argument("workers", type=int)
    p.add_argument("orders", nargs="+", type=lambda s: s if s == "pair" else int(s))
    p.add_argument("--limit", type=int)
    study(**vars(p.parse_args()))
