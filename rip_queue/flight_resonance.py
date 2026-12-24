"""Move one endpoint of the path distribution with every other input fixed."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import flight_smooth as ss
from .data import save, sha
from .g_return import jsonable

fs = ss.fs
ds = fs.ds


def energy(length, gap):
    p = 3 * np.pi / length
    return (gap + p * p / (1 + np.sqrt(1 + (p / ds.es.C) ** 2))) * ds.es.HARTREE


def study(source, extra, conflict, out):
    t = json.loads(conflict.read_bytes())["coherent"]["all"]
    weight = dict(t["weights"])[469152] / 4
    i, law = divmod(39072, len(fs.rp.IDS))
    assert fs.rp.LAWS[law] == (1, 0, 0, 0, 0, 0)
    shape = fs.rp.SHAPES[i]
    file = source / f"{i:03d}.npz"
    with np.load(file, allow_pickle=False) as rec:
        rate = rec["rate"][law]
    # Signed changes in the fractional distance in parts per million.
    shifts = np.array([0, -1, 1, -10, 10, -50, 50, -63.3064973, -100, 100, -500, 500])
    x = -1 / 256 + 1e-6 * shifts
    report = dict(
        code=sha(__file__),
        fit=sha(file),
        conflict=sha(conflict),
        rate=rate,
        weight=weight,
        shifts=shifts,
        targets={},
    )
    for j, n in enumerate(fs.BOTH):
        d = ds.et.search.Detector(ds.sw.LOCAL, extra, n, 54.4)
        w = d.packets[3]
        gap = w["orbitals"][w["visible"][2], 2] - w["orbitals"][0, 2]
        k = 54.4 / ds.es.HARTREE - gap
        momentum = np.sqrt(2 * k + (k / ds.es.C) ** 2)
        shift = 3 * np.pi / (momentum * shape.radius) - 1
        exact = energy(shape.radius * (1 + x), gap)

        def sample(det):
            v, defect = ss.samples(det, shape, law, rate, x)
            return v

        z = sample(d)
        raw = [z]
        for h in ss.fm.WIDTHS:
            a, b = [
                sample(fs.km.ks.Offset(extra, n, round(54.4 + u, 3))) for u in (-h, h)
            ]
            raw.append(ss.fm.rb.fold(a, z, b))
        events = np.stack(raw, axis=1)
        counts = np.array(t["details"]["counts"])[:, j] + weight * (events - events[:1])
        if np.min(counts[..., 1]) <= 0:
            raise ArithmeticError("Invalid denominator")
        y = counts[..., 0] / counts[..., 1]
        errors = ds.et.signed(fs.km.ROWS, y)
        passes = (abs(errors[..., fs.km.ALL]) <= 1).sum(axis=-1)
        np.testing.assert_array_equal(
            passes[0], np.array(t["details"]["priority"])[:, j]
        )
        report["targets"][str(n)] = dict(
            gap=gap,
            shift=shift,
            crossing=exact,
            passes=passes,
            counts=counts,
            signed=errors,
        )
    save(out, jsonable(report))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("source", "extra", "conflict", "out"):
        parser.add_argument(k, type=Path)
    study(**vars(parser.parse_args()))
