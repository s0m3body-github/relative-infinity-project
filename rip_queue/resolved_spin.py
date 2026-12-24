"""Full calibrated library on elastic and Fletcher spin detectors."""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from . import resolved_paths as rp
from .data import sha

ds = rp.ds
ar = ds.sw.ar
KEYS = [(n, e) for n in (34, 36, 12) for e in (57, 77, 107, 147, 197)] + [
    (34, 55.4),
    (34, 58.6),
]


def fold(x):
    return (x[..., 0, :] + 2 * x[..., 1, :] + x[..., 2, :]) / 4


def asymmetry(pair):
    s, t = np.moveaxis(pair, -1, 0)
    if np.any((s < 0) | (t < 0) | (s + t <= 0)) or not np.isfinite(pair).all():
        raise ValueError("Invalid ionization")
    return (s - t) / (s + 3 * t)


def elastic(detector, delta):
    ground = []
    cols = []
    for h, (j, w) in enumerate(detector.packets.items()):
        idx = {tuple(pair): k for k, pair in enumerate(w["labels"])}
        ground.append(delta[:, h, :, idx[w["visible"][0], j]])
        col = dict(detector.mapping[j])[idx[w["visible"][1], j]]
        cols.append(col[:, 0, :] * np.sqrt(detector.d.speed[:, 1, None]))
    a = detector.d.base[:, 0] + np.einsum(
        "bjs,jas->bas", np.stack(ground, axis=1), np.array(cols)
    )
    y = (abs(a) ** 2 @ ds.WEIGHT) * detector.d.speed[:, 0]
    return y[:, detector.d.ix[0][25:]]


def stamp(folder, extra):
    d = rp.stamp(folder, extra)
    for p in (Path(__file__), Path(ar.__file__), ar.f.FILE):
        d[p.name] = sha(p)
    for n, e in KEYS:
        for j in range(1, 17):
            path = (folder if j in ar.laws.SECTORS else extra) / ar.a.name(n, e, j)
            d[path.name] = sha(path)
    return d


def init(folder, extra, nodes):
    global ions, reference, inputs, directory, targets
    directory = nodes
    reference = rp.stamp(folder, extra)
    inputs = stamp(folder, extra)
    ions = json.loads(ar.f.FILE.read_bytes())
    if (
        sha(ar.f.FILE)
        != json.loads(ds.sw.RECORD.read_bytes())["interior"]["inputs"][ar.f.FILE.name]
    ):
        raise ValueError("Changed spin baseline")
    targets = {(n, 100): ds.et.search.Detector(folder, extra, n, 100) for n in (34, 36)}
    for n, e in KEYS:
        packets = ds.et.search.pb.packets(folder, extra, n, e, range(1, 17))
        # Only the full raw column is read here. Leave the angular projection unused.
        det = SimpleNamespace(
            packets=packets,
            mapping={j: [(k, np.zeros(1)) for k in range(3)] for j in packets},
            integral={j: [] for j in packets},
        )
        det.raw = np.array(ions[f"{n}-{e:g}"]["ion"])
        det.weights = np.pi * (2 * np.arange(113) + 1) * ds.es.HARTREE / (2 * e)
        nc = max(len(w["labels"]) for w in packets.values())
        det.active = np.zeros((len(packets), 1, nc), bool)
        for h, (j, w) in enumerate(packets.items()):
            det.active[h, 0, : len(w["labels"])] = (
                w["orbitals"][w["labels"][:, 0], 2] > 0
            )
        targets[n, e] = det


def run(i):
    path = directory / f"{i:03d}.npz"
    with np.load(path, allow_pickle=False) as rec:
        if int(rec["index"]) != i or json.loads(str(rec["inputs"])) != reference:
            raise ValueError("Stale node")
        rate = rec["rate"]
    ids = np.flatnonzero(rate > 0)
    if i == 0:
        ids = np.union1d(ids, np.flatnonzero(rate == 0)[:1])
    pairs = []
    angular = []
    defect = 0.0
    baseline = 0.0
    if len(ids):
        for (n, e), d in targets.items():
            p = rp.Profile(d, rp.SHAPES[i])
            v = rp.return_delta(p.b, *p.inputs(ids, rate[ids]))
            flux = abs(p.b + v) ** 2
            defect = max(defect, np.max(abs(flux.sum(axis=-1) - 1)))
            if e == 100:
                angular.append(elastic(d, v))
                continue
            active = (flux * d.active).sum(axis=-1)
            bare = (abs(p.b) ** 2 * d.active).sum(axis=-1)
            difference = d.raw[1:17] - bare
            err = abs(difference).max()
            if (n, e) == (36, 147):
                np.testing.assert_allclose(err, 6.624260945e-8, atol=1e-12, rtol=0.0)
                baseline = err
                active += difference
            elif err > 1e-8:
                raise ValueError("Unexpected baseline")
            pair = d.weights @ d.raw + np.einsum(
                "j,bjs->bs", d.weights[1:17], active - d.raw[1:17]
            )
            asymmetry(pair)
            pairs.append(pair)
    if defect > 1e-8:
        raise ArithmeticError("Unbalanced spin column")
    return dict(
        ids=ids,
        elastic=np.stack(angular, axis=1) if len(ids) else [],
        pairs=np.stack(pairs, axis=1) if len(ids) else [],
        defect=defect,
        baseline=baseline,
        fit=sha(path),
        inputs=json.dumps(inputs),
    )


def study(folder, extra, nodes, output, workers):
    output.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(
        solver_workers(workers), initializer=init, initargs=(folder, extra, nodes)
    ) as pool:
        for i, t in enumerate(pool.map(run, range(len(rp.SHAPES)))):
            p = output / f"{i:03d}.npz"
            tmp = p.with_suffix(".tmp.npz")
            np.savez_compressed(tmp, **t)
            tmp.replace(p)
            if (i + 1) % 40 == 0:
                print(i + 1, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("folder", "extra", "nodes", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("workers", type=int)
    study(**vars(parser.parse_args()))
