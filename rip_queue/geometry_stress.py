"""Refit after making one fresh energy a stability requirement on both targets."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from copy import copy
from pathlib import Path
import json
import numpy as np
from . import geometry_detector as gd
from . import geometry_pair as pair
from .data import save, sha
from .g_return import jsonable

ga = pair.ga
gp = ga.gp
ks = gp.fm.rb.ks
ab, pool, law, ds = ks.ab, ks.pool, ks.law, ks.ds
E = 54.3944


def columns():
    return ga.columns() + [
        (E, n, j, ga.gc.fs.km.ROWS[j]) for n in gp.fm.BOTH for j in ga.gc.fs.km.ALL
    ]


class Offset:
    """Use the kinetic detector projection with the new complete open waves."""

    def __init__(self, extra, n, e):
        self.e = e
        self.packets = pool.pb.packets(extra, extra, n, e, pool.WIDE)
        self.run = run = gd.assemble(extra, n, e, self.packets)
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


def fresh(folder, source, ids):
    detectors = [Offset(folder, n, E) for n in gp.fm.BOTH]
    batches = []
    worst = 0.0
    for i, shape in enumerate(gp.rp.SHAPES):
        select = ids[ids // 192 == i]
        if not len(select):
            continue
        laws = select % 192
        with np.load(source / f"{i:03d}.npz", allow_pickle=False) as rec:
            rates = rec["rate"][laws]
        x, w = gp.plan(shape)
        parts = []
        for d in detectors:
            t, defect = gp.readout(d, shape, laws, rates, x, w)
            parts.append(t[:, :, ga.gc.fs.km.ALL])
            worst = max(worst, defect)
        batches.append(np.concatenate(parts, axis=2))
    return np.concatenate(batches, axis=1), worst


def study(folder, extra, nodes, source, controls, price, panel, beam, out):
    info, ids, x = ga.read(folder, extra, nodes, source, controls, price)
    old = json.loads(panel.read_bytes())
    if (
        old["digest"] != info["digest"]
        or old["control_digest"] != info["control_digest"]
    ):
        raise ValueError("Stale sweep")
    use = ga.masks(ids)["unmatched"]
    base = ids[pair.pick(ids, [])]
    ids, x = ids[use], x[use]
    order = [0, *range(2, 13)]
    np.testing.assert_array_equal(
        ids, np.concatenate([base + j * ga.pr.STRIDE for j in order])
    )
    y, worst = fresh(beam, source, base)
    y = y[order].reshape(len(ids), 128, 2)
    cols = columns()
    info.update(
        stress=sha(__file__),
        detector=sha(gd.__file__),
        panel=sha(panel),
        fresh_defect=worst,
        columns=[v[:3] for v in cols],
        compared={},
    )
    for key in ("checkpoint", "contrast"):
        path = beam / f"{key}.json"
        data = json.loads(path.read_bytes())
        expected = []
        for n in gp.fm.BOTH:
            p = data["points"][f"{n}-{E}"]
            for j, h in p["inputs"].items():
                if sha(gd.expected(beam, n, E, int(j))) != h:
                    raise ValueError("Beam changed")
            expected.append(p["results"])
        for name in expected[0]:
            j, w = (
                zip(*old["cases"][name]["weights"])
                if key == "checkpoint"
                else zip(
                    *json.loads((beam / "pair.json").read_bytes())["cases"][name][
                        "weights"
                    ]
                )
            )
            loc = np.searchsorted(ids, j)
            np.testing.assert_array_equal(ids[loc], j)
            calc = np.einsum("i,ijk->jk", w, y[loc])
            signed = ds.et.signed([r[-1] for r in cols[570:]], calc[:, 0] / calc[:, 1])
            ref = np.concatenate(
                [np.array(b[name]["signed"])[ga.gc.fs.km.ALL] for b in expected]
            )
            np.testing.assert_allclose(signed, ref, rtol=0.0, atol=2e-7)
            info["compared"][name] = dict(
                source=sha(path), error=max(abs(signed - ref))
            )
    x = np.concatenate((x, y), axis=1)
    initial = ga.pr.seed(cols)
    for k, g in [("faces", [8]), ("extent", [8, 9, 10, 11]), ("all-paths", order)]:
        pick = pair.pick(ids, g)
        t = ga.pr.price(x[pick], cols, ids[pick], initial)
        print(k, t["size"], t.get("maximum"), len(t.get("weights", [])), flush=True)
        info["cases"][k] = t
        save(out, jsonable(info))
        if "weights" in t:
            break


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in (
        "folder",
        "extra",
        "nodes",
        "source",
        "controls",
        "price",
        "panel",
        "beam",
        "out",
    ):
        p.add_argument(k, type=Path)
    study(**vars(p.parse_args()))
