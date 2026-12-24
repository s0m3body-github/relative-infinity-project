"""Hydrogen count mixtures at fixed spin fractions. The 54.4 eV data enter the fit."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

from . import pattern_bounds as pb
from . import pattern_spin as ps
from . import pattern_sweep as sw
from .data import sha
from .g_return import jsonable

WEIGHT = np.array(sw.ar.laws.readout.SPIN_WEIGHTS)


def tests(pairs, rows):
    """Signed distances in count units. Sum over spins before checking the signs."""
    low = np.array([r["lower"] for r in rows])
    high = np.array([r["upper"] for r in rows])
    a, b = np.moveaxis(pairs, -1, 0)
    return np.stack((a - low * b, high * b - a), axis=-1)


class Counts:
    def __init__(self, folder, extra, n):
        data = pb.Detector(folder, extra, n)
        self.original = data.detector
        self.packets = data.packets
        self.beam = sw.ar.laws.inv.beam(
            sw.ar.laws.donors.INPUT, str(n), max(self.packets)
        )
        self.rows = json.loads(sw.RECORD.read_bytes())["interior"]["measurements"][
            "54.4"
        ]
        self.indices = []
        for j, a, l, s in self.beam.det.names:
            if j in self.packets:
                w = self.packets[j]
                idx = {tuple(pair): k for k, pair in enumerate(w["labels"])}
                self.indices.append((j, s, idx[w["visible"][a], l]))
            else:
                self.indices.append(None)

    def batch(self, law, strengths):
        b = self.beam
        d = b.det
        delta, _ = sw.changes(
            self.packets, sw.kernels(law, 54.4, self.packets), strengths
        )
        z = np.stack(
            [
                delta[item[0]][:, item[1], item[2]]
                if item
                else np.zeros(len(strengths), complex)
                for item in self.indices
            ],
            axis=1,
        )
        x = z * b.sqrtw
        a = d.base + (np.hstack((x.real, x.imag)) @ b.map.T).reshape(
            len(x), *d.base.shape
        )
        added = (2 * (b.completed.conj() * z).real + abs(z) ** 2) * b.sqrtw**2
        # The constant integral is split by convention. The two constant
        # contributions sum to the same full baseline for every mixture.
        q = b.initial["two_p"] * WEIGHT + np.stack(
            [added[:, b.p & (b.block % 2 == spin)].sum(axis=1) for spin in (0, 1)],
            axis=1,
        )
        _, s, p0, p1 = np.moveaxis(abs(a) ** 2 * d.speed[..., None] * WEIGHT, 2, 0)
        p = p0 + 2 * p1
        c = a[:, :, 3] * a[:, :, 2].conj() * d.speed[:, 3, None] * WEIGHT
        v = 2 * p0 - p
        h = 25.72 * p + 2.808 * v
        k = 3 * 25.72 - 0.936 * 3
        one = np.broadcast_to(WEIGHT, s.shape)
        num = np.stack(
            [
                s + p,
                s,
                p,
                s,
                p0,
                c.real,
                c.imag,
                9 * v + 3 * p,
                -2 * k / 6.295 * c.real,
                14 * k / 18.59 * c.imag,
            ],
            axis=2,
        )
        den = np.stack([one, one, one, p, p, p, p, h, h, h], axis=2)

        def select(table, shape, integral):
            return np.concatenate(
                [table[:, d.ix[0], d.ix[1]], shape, integral[:, None, :]], axis=1
            ).transpose(0, 2, 1)

        return np.stack(
            (
                select(num, p[:, b.ix], q),
                select(
                    den,
                    np.broadcast_to(q[:, None, :], (len(x), len(b.ix), 2)),
                    one[:, 0],
                ),
            ),
            axis=-1,
        )


def optimize(cube, limit=500):
    """Maximize minimum count slack with independent simplex weights for both spins."""
    # Column generation on the finite grid. Recompute both primal and dual values.
    if cube.ndim != 3 or cube.shape[1] != 2 or not np.isfinite(cube).all():
        raise ValueError("Invalid spin arrays")
    n = cube.shape[-1]
    pool = [(0, 0), (0, 1)]
    both = [np.ascontiguousarray(cube[:, s, :]) for s in (0, 1)]
    for _ in range(limit):
        v = np.stack([both[s][i] for i, s in pool])
        eq = np.eye(2)[[s for _, s in pool]].T
        sol = linprog(
            np.r_[np.zeros(len(pool)), -1],
            A_ub=np.column_stack((-v.T, np.ones(n))),
            b_ub=np.zeros(n),
            A_eq=np.column_stack((eq, np.zeros(2))),
            b_eq=np.ones(2),
            bounds=[(0, None)] * len(pool) + [(None, None)],
            method="highs",
        )
        if not sol.success:
            raise ArithmeticError(sol.message)
        w = np.maximum(0, -sol.ineqlin.marginals)
        w /= sum(w)
        costs = [b @ w for b in both]
        upper = sum(max(c) for c in costs)
        x = np.maximum(0, sol.x[:-1])
        x /= np.array([(eq @ x)[s] for _, s in pool])
        value = min(x @ v)
        if upper - value < 1e-6 or upper < -1e-6 or value > 1e-6:
            return jsonable(
                {
                    "value": value,
                    "upper": upper,
                    "dual": w,
                    "mixture": [
                        (i, s, p) for (i, s), p in zip(pool, x, strict=True) if p > 0
                    ],
                }
            )
        for s, c in enumerate(costs):
            pair = (int(np.argmax(c)), s)
            if pair not in pool:
                pool.append(pair)
    raise ArithmeticError("Undecided optimization")


def init(folder, extra, n):
    global model
    model = Counts(folder, extra, n)


def run(i):
    return model.batch(sw.LAWS[i], ps.GRID)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("n", type=int)
    p.add_argument("workers", type=int)
    p.add_argument("--extra", type=Path)
    args = p.parse_args()
    with ProcessPoolExecutor(
        solver_workers(args.workers),
        initializer=init,
        initargs=(args.folder, args.extra, args.n),
    ) as pool:
        result = list(pool.map(run, ps.SHARED))
    np.savez_compressed(
        args.out,
        values=np.array(result),
        ids=ps.SHARED,
        grid=ps.GRID,
        n=args.n,
        extended=bool(args.extra),
        source=sha(__file__),
    )
