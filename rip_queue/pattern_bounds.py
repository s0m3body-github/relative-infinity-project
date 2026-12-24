"""Numerical interval test for a common strength, independent of calibration or Q."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import NamedTuple

import numpy as np

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

from . import pattern_sweep as sw
from .data import save, sha
from .g_return import jsonable

# No 10 or 140 degree input. Row 16 locates the detector, not its threshold.
ROWS = (16, 19, 15, 22, 25, 5, 6, 8, 34, 40)
ANGLES = (20, 30, 40, 60, 70, 80, 90, 100, 120)
EPS = 1e-7


class Block(NamedTuple):
    k: np.ndarray
    g: np.ndarray
    src: np.ndarray
    detect: np.ndarray


def disk(block, m, h):
    """Enclose all changes in the complex amplitudes in [m-h,m+h]."""
    k, g, src, detect = block
    eye = np.eye(k.shape[-1])
    l = k @ g
    a = eye + m * l
    x = np.linalg.inv(a)

    def norm(z):
        return np.max(np.sum(abs(z), axis=-1), axis=-1)

    # Use x as a preconditioner on the left. Include its measured residual.
    b = x @ l
    residual = eye - x @ a
    rho = norm(residual) + h * norm(b) + 1e-10
    if np.any(rho >= 1) or not np.all(np.isfinite(rho)):
        return None
    y = x @ (k @ src[..., None])
    v = -m * y
    # Residual of the approximate midpoint solution v at any trial t is
    # -t*x*k*src - (x*a + (t-m)*b)*v.
    residual0 = -m * y - x @ a @ v
    slope = -y - b @ v
    worst = abs(residual0) + h * abs(slope) + 1e-11
    remainder = np.max(worst, axis=1)[:, 0] * rho / (1 - rho)
    # Evaluate the affine part before taking absolute values.
    delta = abs(detect @ residual0) + h * abs(detect @ slope)
    error = delta[..., 0] + np.sum(abs(detect), axis=-1) * remainder[:, None]
    return (detect @ v)[..., 0], error


def packets(folder, extra, n, e, js):
    old = sw.ar.laws.load(folder, n, e)
    result = {}
    for j in js:
        if j in old:
            result[j] = old[j]
            continue
        p = extra / sw.ar.a.name(n, e, j)
        with np.load(p, allow_pickle=False) as data:
            w = dict(data)
        if (w["energy"], w["n"], w["j"]) != (e, n, j) or max(
            w[k] for k in ("base_defect", "loaded_defect", "symmetry")
        ) > 1e-7:
            raise ValueError(f"Invalid extension {p}")
        result[j] = w
    return result


class Detector:
    def __init__(self, folder, extra=None, n=34):
        e = 54.4
        js = range(1, 17) if extra else sw.ar.laws.SECTORS
        self.packets = packets(folder, extra, n, e, js)
        self.detector = d = sw.ar.laws.Detector(
            n, e, {j: self.packets[j] for j in sw.ar.laws.SECTORS}
        )
        self.ix = [d.det.angles.index(a) for a in ANGLES]
        self.base = d.det.base[self.ix, 1:]
        self.weights = d.det.speed[self.ix, 1:, None] * np.asarray(
            sw.ar.laws.readout.SPIN_WEIGHTS
        )
        cols, names = sw.ar.laws.angular_columns(e, ANGLES, d.det.speed[self.ix], js)
        detectors = []
        for j, w in self.packets.items():
            idx = {tuple(pair): i for i, pair in enumerate(w["labels"])}
            out = np.zeros((2, len(ANGLES) * 3, 36), complex)
            for a, l, s, t, _ in d.run["partials"]["54.4"][str(j)]["columns"]:
                if not a:
                    continue
                i = idx[w["visible"][a], l]
                for spin, value in enumerate((s, t)):
                    if abs(w["start"][spin, i] - complex(*value)) > 1e-8:
                        raise ValueError("Mismatched angular packet")
                    vec = cols[:, 1:, spin, names.index((j, a, l, spin))].ravel()
                    out[spin] += np.outer(vec, w["outgoing"][spin, i])
            detectors.extend(out)
        self.detect = np.array(detectors)
        self.green = np.concatenate([w["green"] for w in self.packets.values()])
        self.src = np.concatenate([w["incident"] for w in self.packets.values()])
        rows = json.loads(sw.RECORD.read_bytes())["interior"]["measurements"]["54.4"]
        if not all(
            rows[i]["priority"]
            and rows[i]["lower"] <= rows[i]["reference"] <= rows[i]["upper"]
            for i in (*ROWS[1:], 96, 98)
        ):
            raise ValueError("Check original reference")
        if not (
            rows[96]["angle"] == 20
            and rows[98]["angle"] == rows[25]["angle"] == 60
            and rows[96]["channel"] == rows[98]["channel"] == "p_over_Q"
            and rows[25]["channel"] == "two_p"
        ):
            raise ValueError("Wrong detector")
        self.lower = [rows[i]["lower"] - 1e-12 for i in ROWS]
        self.upper = [rows[i]["upper"] + 1e-12 for i in ROWS]
        self.lower[0] = (
            rows[96]["lower"] * rows[25]["lower"] / rows[98]["upper"] - 1e-10
        )
        self.upper[0] = np.inf
        self.cuts = [
            (
                ANGLES.index(rows[i]["angle"]),
                {"two_p": 0, "two_s": 1, "excitation": 2}[rows[i]["channel"]],
            )
            for i in ROWS
        ]
        self.cuts = tuple(np.array(self.cuts).T)

    def block(self, law):
        k = np.concatenate(list(sw.kernels(law, 54.4, self.packets).values()))
        active = np.flatnonzero(np.any(k != 0, axis=(0, 1)))
        return Block(
            k[:, active][:, :, active],
            self.green[:, active][:, :, active],
            self.src[:, active],
            self.detect[:, :, active],
        )

    def collapse(self, vals):
        return vals.reshape(-1, 2, len(ANGLES), 3).sum(0).transpose(1, 2, 0)

    def amplitudes(self, center):
        return self.base + self.collapse(center)

    def counts(self, a):
        s, p0, p1 = (a**2 * self.weights).sum(axis=-1).T
        p = p0 + 2 * p1
        return np.stack((p, s, s + p), axis=1)[self.cuts]

    def check(self, law, depth=17):
        b = self.block(law)
        todo = [(0.0, 1.0, 0)]
        result = {
            "cells": 0,
            "open": 0,
            "level": 0,
            "widths": np.zeros(len(ROWS)),
            "clearance": np.inf,
        }
        while todo:
            m, h, level = todo.pop()
            result["cells"] += 1
            result["level"] = max(level, result["level"])
            span = disk(b, m, h)
            if span is not None:
                center, error = span
                a = abs(self.amplitudes(center))
                radius = self.collapse(error) + EPS
                small = self.counts(np.maximum(0, a - radius))
                large = self.counts(a + radius)
                gap = np.maximum(small - self.upper, self.lower - large)
                if np.any(gap > 0):
                    i = int(np.flatnonzero(gap > 0)[0])
                    result["widths"][i] += h
                    result["clearance"] = min(result["clearance"], gap[i])
                    continue
                if np.all((small >= self.lower) & (large <= self.upper)):
                    result["open"] += 2 * h
                    continue
            if level >= depth or result["cells"] >= 4096:
                result["open"] += 2 * h
            else:
                todo.extend(
                    [(m - h / 2, h / 2, level + 1), (m + h / 2, h / 2, level + 1)]
                )
        if not np.isfinite(result["clearance"]):
            result["clearance"] = None
        if abs(sum(result["widths"]) + result["open"] / 2 - 1) > 1e-12:
            raise ArithmeticError("Incomplete partition")
        return result


def init(folder, extra, n):
    global det
    det = Detector(folder, extra, n)


def run(i):
    return jsonable(det.check(sw.LAWS[i]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("n", type=int, choices=(34, 36))
    p.add_argument("workers", type=int)
    p.add_argument("shards", type=int, nargs="+")
    p.add_argument("--extra", type=Path)
    args = p.parse_args()
    jobs = [i for shard in args.shards for i in sw.indices(shard)]
    paths = [
        (args.folder if j in sw.ar.laws.SECTORS else args.extra)
        / sw.ar.a.name(args.n, 54.4, j)
        for j in (range(1, 17) if args.extra else sw.ar.laws.SECTORS)
    ]
    records = {}
    with ProcessPoolExecutor(
        solver_workers(args.workers),
        initializer=init,
        initargs=(args.folder, args.extra, args.n),
    ) as pool:
        for i, b in zip(jobs, pool.map(run, jobs), strict=True):
            records[i] = b
            if len(records) % 50 == 0:
                print(f"{len(records)}/{len(jobs)}", flush=True)
    save(
        args.out,
        {
            "packets": {s.name: sha(s) for s in paths},
            "code": {**sw.source(), "pattern_bounds.py": sha(__file__)},
            "results": records,
        },
    )
