"""Both coherent and cell returns on every eligible launch and all 910 checks."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
import numpy as np
from . import transit_low as lo
from . import geometry_share as gs
from .data import save, sha
from .g_return import jsonable

r = lo.r
tp = r.tp
ts = r.ts
KEYS = ("coherent", "cell")
OFFSET = 2 * 13 * tp.STRIDE


def active(i, rates):
    take = (rates > 0) & tp.rp.RESOLVED & (tp.rp.MODE != 3)
    if i == 0:
        if rates[0] != 0:
            raise ValueError("Missing bare column")
        take[0] = True
    return np.flatnonzero(take)


def ids(base):
    return np.concatenate([base + f * tp.STRIDE for f in ts.FAMILIES])


def cols():
    return tp.columns() + lo.columns(16.5) + lo.columns(30)


def initialize(folder, extra, source, beam):
    global early
    tp.init(folder, extra, source, beam)
    early = [
        (
            lo.Low(folder, extra, n, e),
            [i for i, t in enumerate(tp.gp.ds.rows()[str(e)]) if t["priority"]],
        )
        for e in (16.5, 30)
        for n in (34, 36)
    ]


def run(job):
    i, stamp, out = job
    path = tp.fm.paths / f"{i:03d}.npz"
    final = out / path.name
    if final.exists():
        return
    with np.load(path, allow_pickle=False) as rec:
        if (
            int(rec["index"]) != i
            or json.loads(str(rec["inputs"])) != tp.fm.spin.reference
        ):
            raise ValueError("Old calibration")
        rates = rec["rate"]
        laws = active(i, rates)
    shape = tp.rp.SHAPES[i]
    x, w = tp.gp.plan(shape)
    w = w[list(ts.FAMILIES)]
    use = w.sum(axis=0) > 0
    x, w = x[use], w[:, use]
    worst = 0.0
    if len(laws):
        y, _, _, _, worst = tp.read(shape, laws, rates[laws], x, w, KEYS)
        parts = [y]
        for d, pick in early:
            z, err = tp.tr.evaluate(d, shape, laws, rates[laws], x, KEYS)
            worst = max(err, worst)
            parts.append(
                np.einsum("fx,klxij->kflij", w, z[..., pick, :], optimize=True)
            )
        data = np.concatenate(parts, axis=3)
    else:
        data = np.empty((2, 5, 0, 910, 2))
    tmp = final.with_suffix(".tmp.npz")
    np.savez(
        tmp, index=i, fit=sha(path), stamp=stamp, laws=laws, data=data, defect=worst
    )
    tmp.replace(final)


def measure(folder, extra, source, beam, out, workers):
    out.mkdir(exist_ok=True, parents=True)
    inputs = ts.stamp(folder, extra, beam)
    for mod in (lo, r, gs):
        inputs[Path(mod.__file__).name] = sha(mod.__file__)
    for n in (34, 36):
        for e in (16.5, 30):
            for j in range(1, 17):
                p = (
                    folder if j in lo.p.fa.ar.laws.SECTORS else extra
                ) / lo.p.fa.ar.a.name(n, e, j)
                inputs[p.name] = sha(p)
    inputs["transit_library.py"] = sha(__file__)
    stamp = hashlib.sha256(json.dumps(inputs, sort_keys=True).encode()).hexdigest()
    with ProcessPoolExecutor(
        solver_workers(workers),
        initializer=initialize,
        initargs=(folder, extra, source, beam),
    ) as pool:
        for i, _ in enumerate(pool.map(run, [(i, stamp, out) for i in range(320)]), 1):
            if i % 5 == 0:
                print(i, 320, flush=True)
    parts = []
    numbers = []
    worst = 0.0
    digest = hashlib.sha256()
    for i in range(320):
        file = out / f"{i:03d}.npz"
        digest.update(sha(file).encode())
        path = source / file.name
        with np.load(path, allow_pickle=False) as rec:
            laws = active(i, rec["rate"])
        with np.load(file, allow_pickle=False) as rec:
            if (
                str(rec["fit"]) != sha(path)
                or int(rec["index"]) != i
                or str(rec["stamp"]) != stamp
                or not float(rec["defect"]) < 1e-8
            ):
                raise ValueError("Stale sweep")
            np.testing.assert_array_equal(laws, rec["laws"])
            data = rec["data"]
            if (
                data.shape != (2, 5, len(laws), 910, 2)
                or not np.isfinite(data).all()
                or np.any(data[..., 1] <= 0)
            ):
                raise ValueError("Bad detector")
            worst = max(worst, float(rec["defect"]))
            parts.append(data)
            numbers.append(i * 192 + laws)
    names = ids(np.concatenate(numbers))
    if len(names) != 58860 or not np.all(np.diff(names) > 0):
        raise ValueError("Changed orbital space")
    return (
        dict(
            inputs=inputs,
            size=len(names),
            defect=worst,
            digest=digest.hexdigest(),
            cases={},
            intervals=[],
        ),
        names,
        np.concatenate(parts, axis=2).reshape(2, len(names), 910, 2),
    )


def study(folder, extra, source, beam, out, workers, pairs):
    info, names, x = measure(folder, extra, source, beam, out, workers)
    table = cols()
    info.update(columns=[t[:3] for t in table], pairs=sha(pairs))
    dest = out / "library.json"
    old = json.loads(pairs.read_bytes())["cases"]["coherent+cell"]
    joint = np.r_[names, names + OFFSET]
    combined = x.reshape(-1, 910, 2)
    replay = tp.errors(r.project(combined, joint, old["weights"]), table)
    info["replay"] = max(abs(replay - old["every_signed"]))
    np.testing.assert_allclose(replay, old["every_signed"], atol=2e-7, rtol=0.0)
    for key in ("nominal", "ten", "all", "both"):
        pick = list(r.sc.indices(table, key)) + list(range(826, 910))
        c = [table[i] for i in pick]
        start = gs.pr.seed(c) + [j for j, t in enumerate(c) if t[0] in (16.5, 30)]
        for label, y, ix in (
            ("cell", x[1], names + OFFSET),
            ("mixed", combined, joint),
        ):
            if (
                key != "nominal"
                and label + "-nominal" in info["cases"]
                and "maximum" in info["cases"][label + "-nominal"]
            ):
                continue
            t = gs.pr.price(y[:, pick], c, ix, start)
            if "weights" in t:
                t["every_signed"] = tp.errors(
                    r.project(combined, joint, t["weights"]), table
                )
            info["cases"][label + "-" + key] = t
            print(label, key, t.get("maximum"), len(t.get("weights", [])), flush=True)
            save(dest, jsonable(info))
        if key == "nominal":
            left, right = x[:, :, pick]
            todo = [(0.0, 1.0)]
            while todo:
                lo0, hi = todo.pop()
                mid = (lo0 + hi) / 2
                y = np.concatenate([gs.interpolate(left, right, q) for q in (lo0, hi)])
                t = gs.pr.price(y, c, joint, start)
                del y
                if "maximum" in t:
                    info["intervals"].append(dict(lo=lo0, hi=hi, **t))
                else:
                    t = gs.pr.price(gs.interpolate(left, right, mid), c, names, start)
                    if "weights" in t:
                        info["common"] = dict(fraction=mid, **t)
                        break
                    if hi - lo0 < 1e-6:
                        info["unresolved"] = [lo0, hi]
                        break
                    todo.extend([(mid, hi), (lo0, mid)])
            del left, right
            save(dest, jsonable(info))
        if "maximum" in info["cases"]["mixed-" + key]:
            break


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "source", "beam", "out"):
        parser.add_argument(k, type=Path)
    parser.add_argument("workers", type=int)
    parser.add_argument("pairs", type=Path)
    study(**vars(parser.parse_args()))
