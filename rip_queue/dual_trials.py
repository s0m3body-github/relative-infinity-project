"""Distributed two-mode calibration and untrained angular reach at 54.4 eV."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np

from . import dual_scan as ds
from .data import sha
from .g_return import jsonable

MODES = ("on", "off", "erase")


def metrics(rows, e, y):
    sel = rows[f"{e:g}"][: y.shape[1]]
    err = abs(ds.et.signed(sel, y))
    mask = np.array([r["priority"] for r in sel])
    passes = (err[:, mask] <= 1).sum(axis=1)
    if e == 54.4:
        return np.column_stack(
            (
                y[:, ds.HOT],
                passes,
                err[:, mask].max(axis=1),
                np.sqrt(np.mean(err[:, mask] ** 2, axis=1)),
                (err[:, ds.GATE] <= 1).sum(axis=1),
                err[:, ds.GATE].max(axis=1),
            )
        )
    return (err <= 1).sum(axis=1) if e == 100 else passes


def hits(x):
    return (
        (x[..., 0] >= 0.413)
        & (x[..., 0] <= 0.429)
        & (x[..., 1] >= 1.92)
        & (x[..., 1] <= 2.42)
    )


class Survey:
    def __init__(self, folder, extra, free=False):
        self.rows = ds.rows()
        self.beams = {
            (n, e): ds.et.search.Detector(folder, extra, n, e)
            for n, e in product((34, 36), (54.4,) if free else (100, 54.4, 50, 54))
        }

    def calibrate(self, i):
        p = {k: ds.Profile(d, ds.dl.PAIRS[i]) for k, d in self.beams.items()}
        rms, rate = ds.fit(p[34, 100], self.rows["100"])
        trained = np.empty((len(MODES), len(ds.IDS), 2, 17))
        for h, n in enumerate((34, 36)):
            for j, mode in enumerate(MODES):
                for pos, e in enumerate((54.4, 100, 50, 54)):
                    a = metrics(self.rows, e, p[n, e].predict(ds.IDS, rate, mode))
                    if not pos:
                        trained[j, :, h, :14] = a
                    else:
                        trained[j, :, h, 13 + pos] = a
        if not np.all(np.isfinite(trained)):
            raise ArithmeticError("Nonfinite transfer")
        return rms, rate, trained, max(t.max_defect for t in p.values())

    def free(self, i, grid=ds.et.GRID):
        blocks = []
        defect = 0.0
        for n in (34, 36):
            p = ds.Profile(self.beams[n, 54.4], ds.dl.PAIRS[i])
            parts = []
            for g in np.array_split(grid, (len(grid) + 5) // 6):
                a = p.predict(np.repeat(ds.IDS, len(g)), np.tile(g, len(ds.IDS)))
                parts.append(
                    metrics(self.rows, 54.4, a).reshape(len(ds.IDS), len(g), -1)
                )
            defect = max(defect, p.max_defect)
            blocks.append(
                np.concatenate(parts, axis=1).reshape(len(ds.IDS) * len(grid), 14)
            )
        data = np.stack(blocks, axis=1)
        if not np.all(np.isfinite(data)):
            raise ArithmeticError("Nonfinite angular search")
        result = {"count": len(data), "defect": defect}
        for name, ids in [("coupled", ds.MIX != 0), ("independent", ds.MIX == 0)]:
            indices = np.flatnonzero(np.repeat(ids, len(grid)))
            a = data[indices]
            y = hits(a).all(axis=1)
            kept = a[:, :, 9].min(axis=1)
            worst = a[:, :, 10].max(axis=1)
            small = a[:, :, 13].max(axis=1)
            win = {}
            for key, score in (
                ("worst", worst),
                ("eight", small),
                ("passes", -kept),
                ("both", np.where(y, -kept, 1)),
            ):
                k = score.argmin()
                if key == "both" and not y[k]:
                    continue
                law, g = divmod(indices[k], len(grid))
                win[key] = {"law": law, "rate": grid[g], "values": a[k]}
            result[name] = {
                "size": len(a),
                "joint": y.sum(),
                "gate": sum(small <= 1),
                "wins": win,
            }
        return result


def stamp(folder, extra):
    d = ds.et.stamp(folder, extra)
    for name in (
        __file__,
        ds.__file__,
        ds.dl.__file__,
        ds.et.search.pb.__file__,
        ds.sw.__file__,
        ds.sw.pe.__file__,
    ):
        d[Path(name).name] = sha(name)
    return d


def init(folder, extra, free):
    global model
    model = Survey(folder, extra, free)


def run(i):
    return model.free(i) if len(model.beams) == 2 else model.calibrate(i)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("extra", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("shard", type=int, choices=(0, 1))
    p.add_argument("workers", type=int)
    p.add_argument("--free", action="store_true")
    args = p.parse_args()
    inputs = stamp(args.folder, args.extra)
    jobs = list(range(args.shard, len(ds.dl.PAIRS), 2))
    args.output.mkdir(exist_ok=True, parents=True)
    tag = "free" if args.free else "fit"
    pending = []
    for i in jobs:
        path = args.output / f"{tag}-{i:03d}.npz"
        if path.exists():
            with np.load(path, allow_pickle=False) as data:
                if json.loads(str(data["inputs"])) != inputs or data["index"] != i:
                    raise ValueError(f"Stale output {path}")
        else:
            pending.append(i)
    with ProcessPoolExecutor(
        solver_workers(args.workers),
        initializer=init,
        initargs=(args.folder, args.extra, args.free),
    ) as pool:
        for j, (i, res) in enumerate(
            zip(pending, pool.map(run, pending), strict=True), 1
        ):
            path = args.output / f"{tag}-{i:03d}.npz"
            record = (
                {"summary": json.dumps(jsonable(res), allow_nan=False)}
                if args.free
                else dict(zip(("rms", "rate", "trained", "defect"), res, strict=True))
            )
            temp = path.with_suffix(".tmp.npz")
            np.savez_compressed(temp, inputs=json.dumps(inputs), index=i, **record)
            temp.replace(path)
            if j % 25 == 0:
                print(f"{tag} {j}/{len(pending)}", flush=True)
