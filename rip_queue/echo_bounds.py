"""Enclose all nonnegative couplings and common return phases at 54.4 eV."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from . import echo_search as search
from . import echo_store as es
from . import echo_trials as trials
from .data import save, sha
from .g_return import jsonable

# No 10 or 140 degrees and no absolute integral constraint.
ROWS = (
    15,
    17,
    19,
    20,
    22,
    23,
    25,
    26,
    27,
    29,
    30,
    34,
    40,
    5,
    6,
    8,
    48,
    52,
    54,
    59,
    60,
    61,
    62,
    63,
    64,
    65,
    66,
    67,
    96,
    97,
    98,
    99,
    100,
    101,
    102,
    103,
)
EPS = 1e-8


def angle(g, u, v):
    """u=2|tan(phi/2)|/k, v=|tan(phi/2)| and k is the nonnegative contact rate."""
    return np.where(g > 0, 2 * np.arctan2(g, u + v * g), 0.0)


def unbounded(t):
    return np.divide(t, 1 - t, out=np.full_like(t, np.inf), where=t != 1)


class Test:
    def __init__(self, p):
        self.p = p
        d = p.detector.d
        self.d = d
        self.base = d.base[:, 1:]
        self.n = np.abs(p.u)
        self.w = d.speed[:, 1:, None] * search.WEIGHTS
        rows = json.loads(es.sw.RECORD.read_bytes())["interior"]["measurements"]["54.4"]
        if not all(rows[i]["priority"] and 20 <= rows[i]["angle"] <= 120 for i in ROWS):
            raise ValueError("Unexpected comparison")
        self.low = np.array([rows[i]["lower"] for i in ROWS]) - 1e-10
        self.high = np.array([rows[i]["upper"] for i in ROWS]) + 1e-10
        self.ix = (
            [d.angles.index(rows[i]["angle"]) for i in ROWS],
            [
                ["two_s", "two_p", "excitation", "lam", "s_over_p", "p_over_Q"].index(
                    rows[i]["channel"]
                )
                for i in ROWS
            ],
        )

    def arg(self, values, spin, mode):
        a, b = unbounded(values.T)[:, :, None, None]
        g = self.p.activity * np.array(es.SPINS[spin])
        if mode == 0:
            with np.errstate(invalid="ignore"):
                return np.where(g > 0, 1 / (1 + a * g), 1.0)
        with np.errstate(invalid="ignore"):
            return angle(g, a, b)

    def factors(self, values, spin, mode):
        x = self.arg(values, spin, mode)
        return x if mode == 0 else np.exp(-1j * mode * x)

    def enclose(self, boxes, spin, mode):
        upper = self.arg(boxes[:, ::2], spin, mode)
        lower = self.arg(boxes[:, 1::2], spin, mode)
        midpoint = (lower + upper) / 2
        if mode == 0:
            center = midpoint
            radius = (upper - lower) / 2
        else:
            center = np.exp(-1j * mode * midpoint)
            radius = 2 * np.sin((upper - lower) / 4)
        a = abs(
            self.base + np.einsum("njs,jacs->nacs", center - 1, self.p.u, optimize=True)
        )
        err = np.einsum("njs,jacs->nacs", radius, self.n, optimize=True) + EPS
        small = np.maximum(0, a - err) ** 2
        large = (a + err) ** 2
        if mode == 0:
            small += np.einsum(
                "njs,jacs->nacs", 1 - upper**2, self.p.power, optimize=True
            )
            large += np.einsum(
                "njs,jacs->nacs", 1 - lower**2, self.p.power, optimize=True
            )
        q = self.p.detector.beam.initial["two_p"] + ((center - 1) * self.p.q).real.sum(
            axis=(1, 2)
        )
        dq = (radius * abs(self.p.q)).sum(axis=(1, 2)) + EPS

        def yields(v):
            s, p0, p1 = np.moveaxis((v * self.w).sum(axis=-1), 2, 0)
            return s, p0, p0 + 2 * p1

        s0, z0, p0 = yields(small)
        s1, z1, p1 = yields(large)

        def select(s, z, p, other, integral, empty):
            def ratio(x, y):
                return np.divide(x, y, out=np.full_like(x, empty), where=y > 0)

            table = np.stack(
                (
                    s,
                    p,
                    s + p,
                    ratio(z, other),
                    ratio(s, other),
                    ratio(p, integral[:, None]),
                ),
                axis=2,
            )
            return table[:, self.ix[0], self.ix[1]]

        return select(s0, z0, p0, p1, q + dq, 0.0), select(
            s1, z1, p1, p0, q - dq, np.inf
        )

    def check(self, spin, mode):
        boxes = np.array([[0.0, 1.0, 0.0, 1.0]])
        cells = 0
        clearance = np.inf
        for level in range(121):
            cells += len(boxes)
            low, high = self.enclose(boxes, spin, mode)
            gap = np.maximum(self.low - high, low - self.high).max(axis=1)
            if np.any(gap > 0):
                clearance = min(clearance, min(gap[gap > 0]))
            boxes = boxes[~(gap > 0)]
            if not len(boxes) or cells >= 20000 or level == 120:
                break
            # Bisect the dimension that changes the phase the most at the lower corner.
            a = boxes[:, ::2]
            b = boxes[:, 1::2]
            if mode:
                first = self.arg(np.column_stack((b[:, 0], a[:, 1])), spin, mode)
                second = self.arg(np.column_stack((a[:, 0], b[:, 1])), spin, mode)
                origin = self.arg(a, spin, mode)
                axis = 2 * (
                    (origin - second).sum(axis=(1, 2))
                    > (origin - first).sum(axis=(1, 2))
                ).astype(int)
            else:
                axis = np.zeros(len(a), int)
            ix = np.arange(len(a))
            mid = (boxes[ix, axis] + boxes[ix, axis + 1]) / 2
            left = boxes.copy()
            left[ix, axis + 1] = mid
            boxes[ix, axis] = mid
            boxes = np.vstack((left, boxes))
        return {
            "cells": cells,
            "depth": level,
            "clearance": clearance if np.isfinite(clearance) else None,
            "remaining": len(boxes),
            "example": boxes[:1],
        }


def init(folder, extra, n):
    global det
    det = search.Detector(folder, extra, n, 54.4)


def run(i):
    t = Test(det.profile(es.SHAPES[i]))
    return jsonable([[t.check(s, m) for s in range(3)] for m in (-1, 1, 0)])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("n", type=int)
    p.add_argument("workers", type=int)
    p.add_argument("--extra", type=Path)
    args = p.parse_args()
    inputs = trials.stamp(args.folder, args.extra)
    inputs[Path(__file__).name] = sha(__file__)
    with ProcessPoolExecutor(
        solver_workers(args.workers),
        initializer=init,
        initargs=(args.folder, args.extra, args.n),
    ) as executor:
        results = []
        for i, r in enumerate(executor.map(run, range(len(es.SHAPES))), 1):
            results.append(r)
            if i % 20 == 0:
                print(i, flush=True)
    save(args.out, {"inputs": inputs, "records": results})
