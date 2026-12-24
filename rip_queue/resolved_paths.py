"""Lossless return in the complete open hydrogen channel basis, in atomic units."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
import numpy as np
from . import kinetic_paths as kp
from .data import sha

ds = kp.ds
LAWS = list(product(range(2), range(2), range(2), range(2), range(4), range(3)))
IDS = np.arange(len(LAWS))
RESOLVED, LOCAL, ARC, NEGATIVE, MODE, SPIN = np.array(LAWS).T
RESOLVED = RESOLVED.astype(bool)
NAMES = ("isolated", "positive", "angular", "matched")
SHAPES = ds.es.SHAPES


def channels(w, j):
    i, ell = w["labels"].T
    e = w["orbitals"][:, 2]
    k = float(w["energy"]) / ds.es.HARTREE - (e[i] - e[0])
    parity = w["orbitals"][i, 0].astype(int) + ell - j
    if np.any(parity % 2):
        raise ValueError("Unexpected angular parity")
    return kp.momentum(k), 1 - 2 * ((parity // 2) % 2)


def return_delta(b, a, phi, u):
    """Apply F-I with a=(1-r)/(1+r). The last axis lists open exits.

    Use sines and cosines so a small positive loading survives even when
    r rounds to 1. A sector with zero loading has no injected amplitude.
    """
    if np.any((a < 0) | (a > 1)) or not np.isfinite(a).all():
        raise ValueError("Invalid coupling")
    c, s = np.cos(phi), np.sin(phi)
    den = np.where(a == 0, 1.0, a * c - 1j * s)
    v = u / den
    h = (u * v * (c - 1j * a * s)).sum(axis=-1, keepdims=True)
    t = np.sqrt(a) * v
    dot = (t * b).sum(axis=-1, keepdims=True)
    return 2 * (t * (dot / np.where(h == 0, 1, h)) - a * c * b / den)


class Profile(ds.Profile):
    """Pad variable channel counts with zero-amplitude, uncoupled rows."""

    def __init__(self, detector, shape):
        self.detector = detector
        self.max_defect = 0.0
        packets = detector.packets
        nj = len(packets)
        nc = max(w["labels"].shape[0] for w in packets.values())
        self.b = np.zeros((nj, 2, nc), complex)
        raw = np.zeros_like(self.b)
        wave = np.zeros_like(raw.real)
        direction = np.zeros_like(wave)
        self.lin = np.zeros((nj, 2, 3), complex)
        self.quad = np.zeros((nj, 2, 3, 3), complex)
        terms = []
        ix = []
        for h, (j, w) in enumerate(packets.items()):
            k = len(w["labels"])
            self.b[h, :, :k] = w["start"]
            raw[h, :, :k] = w["outgoing"] @ ds.es.port(shape, j)
            wave[h, :, :k], direction[h, :, :k] = channels(w, j)
            keys, cols = zip(*detector.mapping[j], strict=True)
            ix.append(keys)
            terms.append(np.stack(cols, axis=-1))
            for key, base, weight in detector.integral[j]:
                pos = keys.index(key)
                self.lin[h, :, pos] = 2 * weight * base.conj()
                self.quad[h, :, pos, pos] = weight
        self.u = np.array(terms)
        self.ix = np.array(ix)[:, None, :]
        power = abs(raw) ** 2
        total = power.sum(axis=-1, keepdims=True)
        valid = total > 1e-20
        weight = np.where(valid, power / np.where(valid, total, 1), 0)
        axis = np.sqrt(weight)
        self.axes = np.stack((0 * axis, axis, axis * direction, axis))
        self.g = (
            np.stack(
                (
                    np.where(valid & (direction != 0), total, 0),
                    np.where(valid, power, 0),
                )
            )
            / 8
        )
        self.wave = shape.radius * np.stack(
            (
                np.broadcast_to(
                    (weight * wave).sum(axis=-1, keepdims=True), wave.shape
                ),
                wave,
            )
        )
        self.shift = -np.angle(raw)

    def inputs(self, ids, rate):
        if np.any(rate < 0) or not np.isfinite(rate).all():
            raise ValueError("Invalid rate")
        axes = (slice(None), None, None, None)
        length = np.where(ARC[ids], np.pi, 1.0)
        phi = self.wave[RESOLVED[ids].astype(int)] * length[axes]
        phi += (NEGATIVE[ids] * np.pi / 2)[axes]
        phi += (MODE[ids] == 3)[axes] * self.shift
        load = (
            rate[axes]
            * self.g[LOCAL[ids]]
            * np.array(ds.es.SPINS)[SPIN[ids], None, :, None]
        )
        return load / (2 + load), phi, self.axes[MODE[ids]]

    def change(self, ids, rate, mode="on"):
        if mode != "on":
            raise ValueError(mode)
        v = return_delta(self.b, *self.inputs(ids, rate))
        err = np.max(abs((abs(self.b + v) ** 2 - abs(self.b) ** 2).sum(axis=-1)))
        if not err < 1e-8:
            raise ArithmeticError(f"Flux defect {err}")
        self.max_defect = max(self.max_defect, err)
        return np.take_along_axis(v, self.ix[None], axis=-1), None


def fit(p, training):
    if (
        p.detector.e != 100
        or len(training) < 25
        or any(
            r["channel"] != "excitation" or r.get("bars") != 2 for r in training[:25]
        )
    ):
        raise ValueError("100 eV training only")

    def loss(rate):
        ids = np.repeat(IDS, rate.shape[1])
        y = np.concatenate(
            [
                p.predict(ids[t : t + 48], rate.ravel()[t : t + 48])
                for t in range(0, len(ids), 48)
            ]
        )
        return np.mean((2 * ds.et.signed(training[:25], y)) ** 2, axis=1).reshape(
            rate.shape
        )

    grid = ds.et.GRID
    scores = loss(np.broadcast_to(grid, (len(IDS), len(grid))))
    i = scores.argmin(axis=1)
    rate = grid[i]
    best = scores[IDS, i]
    left, right = grid[np.maximum(i - 1, 0)], grid[np.minimum(i + 1, len(grid) - 1)]
    for _ in range(12):
        a, b = (left + rate) / 2, (right + rate) / 2
        sa, sb = loss(np.column_stack((a, b))).T
        l = (sa < best) & (sa <= sb)
        h = (sb < best) & (sb < sa)
        left, right = np.where(l, left, np.where(h, rate, a)), np.where(
            h, right, np.where(l, rate, b)
        )
        rate = np.where(l, a, np.where(h, b, rate))
        best = np.minimum(best, np.minimum(sa, sb))
    return np.sqrt(best), rate


def stamp(folder, extra):
    d = kp.stamp(folder, extra)
    d[Path(__file__).name] = sha(__file__)
    return d


def init(folder, extra):
    global model
    model = kp.dt.Survey(folder, extra)


def run(i):
    p = Profile(model.beams[34, 100], SHAPES[i])
    rms, rate = fit(p, model.rows["100"])
    defect = p.max_defect
    angular = []
    other = []
    for (n, e), d in model.beams.items():
        t = p if d is p.detector else Profile(d, SHAPES[i])
        counts = t.counts(*t.change(IDS, rate))
        if e == 54.4:
            angular.append(counts)
        else:
            other.append(counts[:, :, 0])
        defect = max(defect, t.max_defect)
    result = dict(
        rms=rms,
        rate=rate,
        angular=np.stack(angular, axis=1),
        other=np.column_stack(other),
        defect=defect,
    )
    if not all(np.isfinite(v).all() for v in result.values()):
        raise ArithmeticError("Invalid predictions")
    return result


def study(folder, extra, output, workers, shards):
    inputs = stamp(folder, extra)
    if len(set(shards)) != len(shards) or not set(shards) <= set(range(16)):
        raise ValueError("Invalid partition")
    output.mkdir(exist_ok=True, parents=True)
    pending = []
    for i in range(len(SHAPES)):
        if i % 16 not in shards:
            continue
        path = output / f"{i:03d}.npz"
        if path.exists():
            with np.load(path, allow_pickle=False) as rec:
                if json.loads(str(rec["inputs"])) != inputs or int(rec["index"]) != i:
                    raise ValueError(f"Stale {path}")
        else:
            pending.append(i)
    with ProcessPoolExecutor(
        solver_workers(workers), initializer=init, initargs=(folder, extra)
    ) as pool:
        for j, (i, result) in enumerate(
            zip(pending, pool.map(run, pending), strict=True), 1
        ):
            path = output / f"{i:03d}.npz"
            temp = path.with_suffix(".tmp.npz")
            np.savez_compressed(temp, index=i, inputs=json.dumps(inputs), **result)
            temp.replace(path)
            if j % 10 == 0:
                print(j, len(pending), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("folder", "extra", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("workers", type=int)
    parser.add_argument("shards", type=int, nargs="+")
    study(**vars(parser.parse_args()))
