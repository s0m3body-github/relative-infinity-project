"""Allow unrelated singlet and triplet interactions and independent statistical mixtures."""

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
from . import pattern_sweep as sw
from .data import sha

SHARED = [i for i, law in enumerate(sw.LAWS) if law.spin == "shared"]
GRID = np.linspace(-1, 1, 129)


def both(d, law, strengths):
    delta, _ = sw.changes(d.packets, sw.kernels(law, 54.4, d.packets), strengths)
    amp = np.broadcast_to(d.base, (len(strengths), *d.base.shape)).copy()
    for j, w in d.packets.items():
        cols, names = sw.ar.laws.angular_columns(
            54.4, pb.ANGLES, d.detector.det.speed[d.ix], [j]
        )
        idx = {tuple(pair): k for k, pair in enumerate(w["labels"])}
        for a, l, s, t, _ in d.detector.run["partials"]["54.4"][str(j)]["columns"]:
            if a:
                k = idx[w["visible"][a], l]
                for spin in (0, 1):
                    amp[:, :, :, spin] += (
                        delta[j][:, spin, k, None, None]
                        * cols[:, 1:, spin, names.index((j, a, l, spin))]
                    )
    y = abs(amp) ** 2 * d.weights
    return quantities(d, y)


def quantities(d, y):
    # Axes are sample, angle, channel, spin.
    s, p0, p1 = np.moveaxis(y, 2, 0)
    p = p0 + 2 * p1
    v = np.stack((p, s, s + p), axis=2)[:, d.cuts[0], d.cuts[1]]
    return np.concatenate([v, s, p, p0], axis=1).transpose(0, 2, 1)


def tests(d):
    rows = json.loads(sw.RECORD.read_bytes())["interior"]["measurements"]["54.4"]
    eye = np.eye(len(pb.ROWS) + 3 * len(pb.ANGLES))
    s, p, p0 = np.split(eye[len(pb.ROWS) :], 3)
    cuts, edges, names = [], [], []
    for k, i in enumerate(pb.ROWS):
        for sign, edge in ((1, d.lower[k]), (-1, d.upper[k])):
            if not np.isfinite(edge):
                continue
            cuts.append(sign * eye[k])
            edges.append(sign * edge)
            names.append((i, sign))
    for i, r in enumerate(rows):
        if not (
            r["priority"]
            and r["angle"] in pb.ANGLES
            and r["channel"] in ("two_s", "lam", "s_over_p")
            and i not in pb.ROWS
        ):
            continue
        j = pb.ANGLES.index(r["angle"])
        for sign, side in ((1, "lower"), (-1, "upper")):
            if r["channel"] == "two_s":
                cuts.append(sign * s[j])
                edges.append(sign * r[side])
            else:
                cuts.append(
                    sign
                    * ((s if r["channel"] == "s_over_p" else p0)[j] - r[side] * p[j])
                )
                edges.append(0.0)
            names.append((i, sign))
    return np.array(cuts), np.array(edges), names


def separate(a, b, c, edge):
    # Constraint generation. The LP only proposes nonnegative weights.
    n = len(c)
    matrix = []
    weights = np.ones(n) / n
    for _ in range(400):
        cost = weights @ c
        left, right = a @ cost, b @ cost
        i, j = int(np.argmax(left)), int(np.argmax(right))
        margin = float(weights @ edge - left[i] - right[j])
        if margin > 1e-8:
            return {"margin": margin, "weights": weights}
        matrix.append(np.r_[c @ (a[i] + b[j]) - edge, 1])
        sol = linprog(
            np.r_[np.zeros(n), -1],
            A_ub=np.array(matrix),
            b_ub=np.zeros(len(matrix)),
            A_eq=np.array([np.r_[np.ones(n), 0]]),
            b_eq=[1],
            bounds=[(0, None)] * n + [(None, None)],
            method="highs",
        )
        if not sol.success or sol.x[-1] <= 1e-8:
            return None
        weights = np.maximum(sol.x[:-1], 0)
    return None


def init(folder, extra, n):
    global detector
    detector = pb.Detector(folder, extra, n)


def run(i):
    return both(detector, sw.LAWS[i], GRID)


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
        result = list(pool.map(run, SHARED))
    np.savez_compressed(
        args.out,
        values=np.array(result),
        ids=SHARED,
        grid=GRID,
        n=args.n,
        extended=bool(args.extra),
        source=sha(__file__),
    )
