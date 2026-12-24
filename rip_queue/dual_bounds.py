"""Numerically enclose all nonnegative strengths of each fixed two-line geometry."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from . import dual_trials as dt
from .data import save, sha
from .g_return import jsonable

ds = dt.ds
ROWS = (15, 8, 66, 19, 22, 25, 48, 54, 65, 67, 5, 6, 34, 40)
EPS = 1e-8


def factors(x, g):
    # k=(x/(1-x))^4. Include k=0 and the limit as k tends to infinity.
    u = (1 - x[:, None, None, None]) ** 4
    d = u + x[:, None, None, None] ** 4 * g
    return np.divide(u, d, out=np.ones_like(d), where=d > 0)


def disks(r0, r1, z):
    """F is a quotient with bilinear denominator in the two prompt factors."""
    a, b, d = z[..., 0, 0], z[..., 0, 1], z[..., 1, 1]
    det = a * d - b * b
    x, y = np.moveaxis((r0 + r1) * 0.5, -1, 0)
    h, k = np.moveaxis((r1 - r0) * 0.5, -1, 0)
    den = (1 - x * a) * (1 - y * d) - x * y * b * b
    dx = y * det - a
    dy = x * det - d
    dd = h * abs(dx) + k * abs(dy) + h * k * abs(det)
    lower = abs(den) - dd - 1e-13
    safe = np.where(lower > 0, lower, 1.0)

    def diag(n, nx, ny, nxy):
        c = n / den
        err = (
            h * abs(nx - c * dx)
            + k * abs(ny - c * dy)
            + h * k * abs(nxy - c * det)
            + 3e-13
        ) / safe
        return c, err

    f, u = diag(x - a - x * y * d + y * det, 1 - y * d, det - x * d, -d)
    g, v = diag(y - d - x * y * a + x * det, det - y * a, 1 - x * a, -a)

    def trans(r):
        return np.sqrt((1 - r[..., 0] ** 2) * (1 - r[..., 1] ** 2))

    t0, t1 = trans(r1), trans(r0)
    c = -b * (t0 + t1) * 0.5 / den
    w = (abs(b) * (t1 - t0) * 0.5 + abs(c) * dd + 3e-13) / safe

    def bound(m, err):
        wide = (lower <= 0) | (err >= 1)
        return np.where(wide, 0.0, m), np.where(wide, 1.0, err)

    return bound(f, u), bound(g, v), bound(c, w)


class Panel:
    def __init__(self, p):
        self.p = p
        d = p.detector.d
        self.rows = rows = ds.rows()["54.4"]
        if not all(rows[i]["priority"] for i in (*ROWS, 96, 99)):
            raise ValueError("Reference must pass")
        self.lower = (
            np.array(
                [rows[i]["lower"] for i in ROWS]
                + [rows[96]["lower"] / rows[99]["upper"]]
            )
            - 1e-9
        )
        self.upper = (
            np.array(
                [rows[i]["upper"] for i in ROWS]
                + [rows[96]["upper"] / rows[99]["lower"]]
            )
            + 1e-9
        )
        angles = sorted({rows[i]["angle"] for i in (*ROWS, 96, 99)})
        self.ix = (
            [angles.index(rows[i]["angle"]) for i in ROWS],
            [
                ["two_s", "two_p", "excitation", "lam", "s_over_p"].index(
                    rows[i]["channel"]
                )
                for i in ROWS
            ],
        )
        self.forward, self.side = angles.index(20), angles.index(70)
        use = [d.angles.index(i) for i in angles]
        self.base = d.base[use, 1:]
        self.w = d.speed[use, 1:]
        self.maps = [
            p.u[:, use][:, :, :, s, :]
            .transpose(0, 3, 1, 2)
            .reshape(-1, len(angles) * 3)
            for s in (0, 1)
        ]
        self.absmap = [abs(v) for v in self.maps]

    def enclose(self, ids, lo, hi):
        p = self.p
        g = p.g * ds.MASK[ids, None, :, None]
        (f, u), (b, v), (c, w) = disks(
            factors(hi, g), factors(lo, g), p.z[ids, None, None]
        )
        x, y = np.moveaxis(p.x, -1, 0)
        delta = np.stack(((f - 1) * x + c * y, (b - 1) * y + c * x), axis=-1)
        rad = np.stack((u * abs(x) + w * abs(y), v * abs(y) + w * abs(x)), axis=-1)

        def apply(z, mat):
            a = np.stack(
                [z[:, :, s, :].reshape(len(ids), -1) @ mat[s] for s in (0, 1)], axis=-1
            )
            return a.reshape(len(ids), *self.base.shape)

        a = abs(self.base + apply(delta, self.maps))
        err = apply(rad, self.absmap) + EPS

        def yields(v):
            s, p0, p1 = np.moveaxis((v**2 @ ds.WEIGHT) * self.w, 2, 0)
            return s, p0, p0 + 2 * p1

        s0, z0, p0 = yields(np.maximum(a - err, 0))
        s1, z1, p1 = yields(a + err)

        def select(s, z, p, other, empty):
            def ratio(x, y):
                return np.divide(x, y, out=np.full_like(x, empty), where=y > 0)

            t = np.stack((s, p, s + p, ratio(z, other), ratio(s, other)), axis=-1)
            return np.column_stack(
                (
                    t[:, self.ix[0], self.ix[1]],
                    ratio(p[:, self.forward], other[:, self.side]),
                )
            )

        return select(s0, z0, p0, p1, 0.0), select(s1, z1, p1, p0, np.inf)

    def check(self):
        ids = ds.IDS
        lo = np.zeros(len(ids))
        hi = np.ones(len(ids))
        count = 0
        margin = np.inf
        cuts = np.zeros(len(self.lower), int)
        for level in range(52):
            count += len(ids)
            a, b = self.enclose(ids, lo, hi)
            distance = np.maximum(self.lower - b, a - self.upper)
            bad = distance.max(axis=1) > 0
            if np.any(bad):
                margin = min(margin, distance[bad].max(axis=1).min())
                cuts += np.bincount(distance[bad].argmax(axis=1), minlength=len(cuts))
            ids, lo, hi = ids[~bad], lo[~bad], hi[~bad]
            if not len(ids) or count >= 150000 or level == 51:
                break
            mid = (lo + hi) * 0.5
            ids, lo, hi = np.tile(ids, 2), np.r_[lo, mid], np.r_[mid, hi]
        return {
            "cells": count,
            "depth": level,
            "cuts": cuts,
            "gap": margin,
            "remaining": len(ids),
            "examples": np.column_stack([ids, lo, hi])[:4],
        }


def init(folder, extra, n):
    global det
    det = ds.et.search.Detector(folder, extra, n, 54.4)


def run(i):
    return jsonable(Panel(ds.Profile(det, ds.dl.PAIRS[i])).check())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("extra", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("n", type=int)
    p.add_argument("workers", type=int)
    args = p.parse_args()
    inputs = dt.stamp(args.folder, args.extra)
    inputs[Path(__file__).name] = sha(__file__)
    with ProcessPoolExecutor(
        solver_workers(args.workers),
        initializer=init,
        initargs=(args.folder, args.extra, args.n),
    ) as pool:
        results = []
        for i, item in enumerate(pool.map(run, range(len(ds.dl.PAIRS))), 1):
            results.append(item)
            if i % 50 == 0:
                save(args.out, {"inputs": inputs, "n": args.n, "records": results})
                print(i, sum(x["remaining"] for x in results), flush=True)
