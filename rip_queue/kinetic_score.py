"""Independent off-energy detectors and trained kinetic responses on the full beam."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from copy import copy
from pathlib import Path
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from . import kinetic_paths as kp
from . import pattern_pool as pool
from .data import sha

ds = kp.ds
ab = pool.ab
law = ds.et.search.laws
WIDTHS = (0.0, 0.01, 0.025)


class Offset:
    """Rebuild the angular and integral maps at the specified energy."""

    def __init__(self, extra, n, e):
        self.e = e
        self.packets = pool.pb.packets(extra, extra, n, e, pool.WIDE)
        self.run = run = ab.orbital_shape.raw_target(n, e, ds.sw.LOCAL.parent / "beam")
        self.beam = b = copy(law.inv.beam(law.donors.INPUT, str(n), 16))
        self.d = d = copy(b.det)
        table = [ab.readout.amplitudes(run, e, a) for a in d.angles]
        d.speed = np.array([[s for s, _ in row] for row in table])
        d.base = np.array([[a for _, a in row] for row in table])
        proj = ab.radial_supply.project(run, 320, e)
        b.initial, _ = ab.radial_supply.counts(run, proj, e)
        cols, names = law.angular_columns(e, d.angles, d.speed, pool.WIDE)
        self.mapping = {}
        self.integral = {}
        for j, w in self.packets.items():
            idx = {tuple(pair): k for k, pair in enumerate(w["labels"])}
            self.mapping[j] = []
            self.integral[j] = []
            weight = np.pi * (2 * j + 1) * ds.es.HARTREE / (2 * e) * ds.WEIGHT
            born = {(a, l): complex(x, y) for a, l, x, y in proj["projected"][str(j)]}
            for a, l, s, t, first in run["partials"][str(float(e))][str(j)]["columns"]:
                k = idx[w["visible"][a], l]
                base = np.array([complex(*s), complex(*t)])
                np.testing.assert_allclose(
                    w["start"][:, k], base + int(a == 0), atol=1e-8, rtol=0.0
                )
                if a:
                    block = sum(
                        cols[:, 1:, :, names.index((j, a, l, spin))] for spin in (0, 1)
                    )
                    self.mapping[j].append((k, block))
                if a == 2:
                    self.integral[j].append((k, base + born[a, l] - 1j * first, weight))


def gate(y):
    rows = ds.rows()["54.4"]
    q = [rows[i] for i in kp.db.ROWS]
    low = [r["lower"] for r in q] + [rows[96]["lower"] / rows[99]["upper"]]
    high = [r["upper"] for r in q] + [rows[96]["upper"] / rows[99]["lower"]]
    v = np.concatenate(
        (y[..., kp.db.ROWS], (y[..., 96] / y[..., 99])[..., None]), axis=-1
    )
    return ((v >= low) & (v <= high)).sum(axis=-1)


def init(extra, nodes):
    global beams, offsets, folder, measurements
    folder = nodes
    model = kp.dt.Survey(ds.sw.LOCAL, extra)
    beams = model.beams
    measurements = model.rows
    offsets = {
        (n, u): Offset(extra, n, round(54.4 + u, 3))
        for n in (34, 36)
        for h in WIDTHS[1:]
        for u in (-h, h)
    }


def run(i):
    path = folder / f"fit-{i:03d}.npz"
    with np.load(path, allow_pickle=False) as rec:
        rate = rec["rate"]
        expected = rec["trained"][0]
    pair = ds.dl.PAIRS[i]
    ids = np.flatnonzero(rate != 0)
    if i == 0:
        ids = np.union1d(ids, np.flatnonzero(rate == 0)[:1])
    if not len(ids):
        return None

    def counts(d):
        p = kp.Profile(d, pair)
        return p.counts(*p.change(ids, rate[ids]))

    angular = np.empty((len(ids), len(WIDTHS), 2, 106, 2))
    other = []
    for (n, e), d in beams.items():
        v = counts(d)
        j = int(n == 36)
        m = kp.dt.metrics(measurements, e, v[:, :, 0] / v[:, :, 1])
        if e == 54.4:
            np.testing.assert_allclose(m, expected[ids, j, :14], rtol=0.0, atol=2e-8)
            angular[:, 0, j] = v
            for k, width in enumerate(WIDTHS[1:], 1):
                a, c = (counts(offsets[n, u]) for u in (-width, width))
                angular[:, k, j] = (a + 2 * v + c) / 4
        else:
            np.testing.assert_allclose(
                m, expected[ids, j, {100: 14, 50: 15, 54: 16}[e]], atol=0.0, rtol=0.0
            )
            other.append(v[:, :, 0])
    return dict(
        ids=i * len(ds.IDS) + ids,
        angular=angular,
        other=np.column_stack(other),
        fit=sha(path),
    )


def stamp(extra):
    hashes = kp.stamp(ds.sw.LOCAL, extra)
    for path in (__file__, pool.__file__, ab.__file__, ab.radial_supply.__file__):
        hashes[Path(path).name] = sha(path)
    for n in (34, 36):
        for h in WIDTHS[1:]:
            for u in (-h, h):
                e = round(54.4 + u, 3)
                for j in pool.WIDE:
                    p = extra / ds.sw.ar.a.name(n, e, j)
                    hashes[p.name] = sha(p)
                raw = ds.sw.LOCAL.parent / "beam" / f"n{n}-r40"
                hashes[f"raw-{n}-{e:g}"] = [
                    sha(raw / f"{e:g}-{j}.json") for j in range(113)
                ]
    return hashes


def study(nodes, extra, out, workers):
    out.mkdir(exist_ok=True, parents=True)
    inputs = stamp(extra)
    queue = []
    for i in range(len(ds.dl.PAIRS)):
        p = out / f"{i:03d}.npz"
        if p.exists():
            with np.load(p, allow_pickle=False) as rec:
                if json.loads(str(rec["inputs"])) != inputs or str(rec["fit"]) != sha(
                    nodes / f"fit-{i:03d}.npz"
                ):
                    raise ValueError(f"Stale {p}")
        else:
            queue.append(i)
    with ProcessPoolExecutor(
        solver_workers(workers), initializer=init, initargs=(extra, nodes)
    ) as executor:
        for j, (i, v) in enumerate(
            zip(queue, executor.map(run, queue), strict=True), 1
        ):
            p = out / f"{i:03d}.npz"
            if v is None:
                v = dict(ids=np.array([], int), fit=sha(nodes / f"fit-{i:03d}.npz"))
            q = p.with_suffix(".tmp.npz")
            np.savez(q, inputs=json.dumps(inputs), **v)
            q.replace(p)
            if j % 50 == 0:
                print(j, len(queue), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("nodes", "extra", "out"):
        p.add_argument(name, type=Path)
    p.add_argument("workers", type=int)
    study(**vars(p.parse_args()))
