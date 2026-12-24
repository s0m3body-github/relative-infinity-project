"""One contact rate from 100 eV, matched phase erasure and a free-rate diagnostic."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np

from . import echo_search as search
from . import echo_store as es
from .data import save, sha
from .g_return import jsonable

# Bare plus 96 logarithmic strengths from 2^-16 through 2^8.
GRID = np.r_[0.0, np.exp2(np.linspace(-16.0, 8.0, 96))]
LOOP, SPIN = np.array(list(product(range(len(es.LOOPS)), range(3)))).T
COLUMNS = 14
HOT = [96, 68, 105, 15, 8, 66, 16]


def factors(shape, activity, e, loop, spin, strength):
    geom, slow, sign = np.array(es.LOOPS)[loop].T
    z = sign * np.exp(1j * es.phase(e, shape.radius, slow, geom))
    g = np.asarray(strength)[:, None, None] * np.array(es.SPINS)[spin, None, :]
    r = 1 / (1 + g * activity)
    return es.factor(z[:, None, None], r), r


def signed(rows, y):
    low, obs, high = np.array([[r["lower"], r["observed"], r["upper"]] for r in rows]).T
    delta = y - obs
    return delta / np.where(delta >= 0, high - obs, obs - low)


def fit(p, rows):
    if p.detector.e != 100 or any(
        r["channel"] != "excitation" or r["bars"] != 2 for r in rows[:25]
    ):
        raise ValueError("Original calibration only")

    def loss(rate):
        g = np.broadcast_to(rate, (len(LOOP), len(np.atleast_2d(rate)[0])))
        f, _ = factors(
            p.shape,
            p.activity,
            100,
            np.repeat(LOOP, g.shape[1]),
            np.repeat(SPIN, g.shape[1]),
            g.ravel(),
        )
        y = p.counts(f)[:, :, 0]
        return np.mean((2 * signed(rows[:25], y)) ** 2, axis=1).reshape(g.shape)

    scores = loss(GRID)
    i = np.argmin(scores, axis=1)
    best = scores[np.arange(len(i)), i]
    rate = GRID[i]
    left, right = GRID[np.maximum(i - 1, 0)], GRID[np.minimum(i + 1, len(GRID) - 1)]
    for _ in range(12):
        # Refine the cell next to the best sampled value without assuming convexity.
        options = np.stack(
            (left, (left + rate) / 2, rate, (rate + right) / 2, right), axis=1
        )
        v = loss(options)
        k = v.argmin(axis=1)
        ids = np.arange(len(k))
        left, rate, right = (
            options[ids, h] for h in (np.maximum(k - 1, 0), k, np.minimum(k + 1, 4))
        )
        best = v[ids, k]
    return np.sqrt(best), rate


def metrics(rows, energy, pairs):
    y = pairs[:, :, 0] / pairs[:, :, 1]
    sel = rows[: len(y[0])]
    err = abs(signed(sel, y))
    mask = np.array([r["priority"] for r in sel])
    passes = (err[:, mask] <= 1).sum(axis=1)
    if energy == 54.4:
        return np.column_stack(
            (
                y[:, HOT],
                passes,
                np.max(err[:, mask], axis=1),
                np.mean(err[:, mask] ** 2, axis=1) ** 0.5,
            )
        )
    return np.column_stack(
        (passes, np.max(err[:, mask], axis=1), (err <= 1).sum(axis=1))
    )


class Survey:
    def __init__(self, folder, extra):
        self.rows = json.loads(es.sw.RECORD.read_bytes())["interior"]["measurements"]
        self.beams = {
            (n, e): search.Detector(folder, extra, n, e)
            for n, e in product((34, 36), (100, 54.4, 50, 54))
        }

    def run(self, i):
        shape = es.SHAPES[i]
        profiles = {k: d.profile(shape) for k, d in self.beams.items()}
        rms, rate = fit(profiles[34, 100], self.rows["100"])
        trained = np.empty((2, len(LOOP), 2, COLUMNS))

        def evaluate(p, loop, spin, g):
            e = p.detector.e
            f, r = factors(shape, p.activity, e, loop, spin, g)
            return [
                metrics(self.rows[f"{e:g}"], e, p.counts(x, erase))
                for erase, x in ((False, f), (True, r))
            ]

        for h, n in enumerate((34, 36)):
            for e in (100, 54.4, 50, 54):
                a, b = evaluate(profiles[n, e], LOOP, SPIN, rate)
                m = np.stack((a, b))
                if e == 54.4:
                    trained[:, :, h, :10] = m
                elif e == 100:
                    trained[:, :, h, 10] = m[:, :, 2]
                elif e == 50:
                    trained[:, :, h, 11] = m[:, :, 0]
                else:
                    trained[:, :, h, 12:] = m[:, :, :2]
        # All choices regardless of the fit. Compare photons on the identical grids.
        summary = []
        for start in range(0, len(GRID), 10):
            g = GRID[start : start + 10]
            loop = np.repeat(LOOP, len(g))
            spin = np.repeat(SPIN, len(g))
            x = np.tile(g, len(LOOP))
            results = np.stack(
                [evaluate(profiles[n, 54.4], loop, spin, x) for n in (34, 36)], axis=2
            )
            summary.append(results.reshape(2, len(LOOP), len(g), 2, 10))
        a = np.concatenate(summary, axis=2).reshape(2, -1, 2, 10)
        h = a[:, :, :, 0]
        r = a[:, :, :, 1]
        good = (h >= 0.413) & (h <= 0.429)
        ratio = (r >= 1.92) & (r <= 2.42)
        success = (good & ratio).all(axis=2)
        worst = a[:, :, :, 8].max(axis=2)
        best = worst.argmin(axis=1)
        peak = h.min(axis=2).argmax(axis=1)
        grid = {
            "count": h.shape[1],
            "h20": h.max(axis=1),
            "max_shared": h.min(axis=2).max(axis=1),
            "peak": peak,
            "both_h20": good.all(axis=2).sum(axis=1),
            "both_ratio": ratio.all(axis=2).sum(axis=1),
            "joint": success.sum(axis=1),
            "passes": a[:, :, :, 7].min(axis=2).max(axis=1),
            "paired_passes": np.where(success, a[:, :, :, 7].min(axis=2), 0).max(
                axis=1
            ),
            "best": best,
            "best_rows": a[np.arange(2), best],
            "minimum": worst.min(axis=1),
        }
        if not np.all(np.isfinite(a)) or not np.all(np.isfinite(trained)):
            raise ArithmeticError("Nonfinite counts")
        return {
            "i": i,
            "rms": rms,
            "rate": rate,
            "trained": trained,
            "grid": grid,
            "defect": max(p.flux_defect for p in profiles.values()),
        }


def init(folder, extra):
    global model
    model = Survey(folder, extra)


def run(i):
    return jsonable(model.run(i))


def stamp(folder, extra):
    paths = [
        Path(p)
        for p in (
            __file__,
            es.__file__,
            search.__file__,
            es.sw.RECORD,
            search.laws.donors.INPUT,
        )
    ]
    for n, e in product((34, 36), (100, 54.4, 50, 54)):
        for j in range(1, 17) if extra else search.laws.SECTORS:
            paths.append(
                (folder if j in search.laws.SECTORS else extra)
                / es.sw.ar.a.name(n, e, j)
            )
    return {p.name: sha(p) for p in paths}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("shard", type=int, choices=(0, 1))
    p.add_argument("workers", type=int)
    p.add_argument("--extra", type=Path)
    args = p.parse_args()
    inputs = stamp(args.folder, args.extra)
    jobs = list(range(args.shard, len(es.SHAPES), 2))
    results = []
    with ProcessPoolExecutor(
        solver_workers(args.workers),
        initializer=init,
        initargs=(args.folder, args.extra),
    ) as executor:
        for i, r in enumerate(executor.map(run, jobs), 1):
            results.append(r)
            if i % 20 == 0 or i == len(jobs):
                print(f"{i}/{len(jobs)}", flush=True)
                save(args.out, {"inputs": inputs, "records": results})
