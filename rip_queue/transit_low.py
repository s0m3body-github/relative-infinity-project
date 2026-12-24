"""Ask whether any common weights also cover the priority low-energy hydrogen data."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from . import transit_robust as r
from . import transit_predict as p
from .data import save, sha
from .g_return import jsonable

tp = r.tp
law = tp.st.law


def columns(e):
    return [
        (e, n, j, t)
        for n in (34, 36)
        for j, t in enumerate(tp.gp.ds.rows()[str(e)])
        if t["priority"]
    ]


class Low:
    """Use the beam angular readout without any integrated-light measurements."""

    def __init__(self, folder, extra, n, e):
        self.e = e
        self.packets = p.fa.pool.pb.packets(folder, extra, n, e, range(1, 17))
        d = self.d = law.rp.basis(law.donors.INPUT, f"{n}-{e:g}", 16)
        self.beam = SimpleNamespace(initial={"two_p": 1.0}, ix=[])
        if max(d.ix[1]) >= 10 or len(d.ix[1]) != len(tp.gp.ds.rows()[str(e)]):
            raise ValueError("Unexpected low-energy observable")
        cols, names = law.angular_columns(e, d.angles, d.speed, self.packets)
        self.mapping = {}
        self.integral = {}
        for j, w in self.packets.items():
            idx = {tuple(pair): k for k, pair in enumerate(w["labels"])}
            self.mapping[j] = []
            self.integral[j] = []
            for a, l in ((1, j), (2, j - 1), (2, j + 1)):
                k = idx[w["visible"][a], l]
                block = sum(cols[:, 1:, :, names.index((j, a, l, s))] for s in (0, 1))
                self.mapping[j].append((k, block))


def data(folder, extra, source, e):
    detectors = [Low(folder, extra, n, e) for n in (34, 36)]
    parts = []
    worst = 0.0
    for i, laws, _, _ in r.ts.jobs({}, source):
        shape = tp.rp.SHAPES[i]
        x, w = tp.gp.plan(shape)
        w = w[list(r.ts.FAMILIES)]
        use = w.sum(axis=0) > 0
        with np.load(source / f"{i:03d}.npz", allow_pickle=False) as rec:
            rates = rec["rate"][laws]
        blocks = []
        for d in detectors:
            y, err = tp.tr.evaluate(d, shape, laws, rates, x[use], p.KEYS)
            worst = max(err, worst)
            blocks.append(
                np.einsum("fx,klxij->kflij", w[:, use], y[..., :-1, :], optimize=True)
            )
        parts.append(np.stack(blocks, axis=3))
    a = np.concatenate(parts, axis=2).reshape(len(p.KEYS), 510, 2, -1, 2)
    if (
        a.shape[3] != len(tp.gp.ds.rows()[str(e)])
        or not np.isfinite(a).all()
        or a[..., 1].min() <= 0
    ):
        raise ArithmeticError("Invalid counts")
    return a, worst


def study(folder, extra, source, beam, nodes, score, audit, out):
    info, ids, x = r.sc.load(folder, extra, source, beam, nodes)
    prior = json.loads(score.read_bytes())
    direct = json.loads(audit.read_bytes())
    if info["digest"] != prior["digest"] or sha(score) != direct["score"]:
        raise ValueError("Changed inputs")
    info.update(
        code=sha(__file__),
        score=sha(score),
        audit=sha(audit),
        cases={},
        replay=0.0,
        errors={},
        measurements={},
    )
    mats = {}
    for e in (16.5, 30):
        z, err = data(folder, extra, source, e)
        info["errors"][e] = err
        rows = tp.gp.ds.rows()[str(e)]
        info["measurements"][e] = rows
        for j, key in enumerate(p.KEYS):
            for h, n in enumerate((34, 36)):
                y = r.project(z[j, :, h], ids, prior["cases"][key]["both"]["weights"])
                ref = direct["results"][key]["beams"][f"{n}-{e}"]["signed"]
                signed = tp.errors(y, [(row,) for row in rows])
                np.testing.assert_allclose(signed, ref, rtol=0.0, atol=2e-7)
                info["replay"] = max(info["replay"], max(abs(signed - ref)))
        mats[e] = z[:, :, :, [i for i, t in enumerate(rows) if t["priority"]]].reshape(
            len(p.KEYS), len(ids), -1, 2
        )
    for j, key in enumerate(p.KEYS):
        trials = info["cases"][key] = {}
        for e in (16.5, 30):
            c = columns(e)
            y = mats[e][j]
            t = r.sc.pr.ft.decide(y, c, ids)
            trials[f"{e}-only"] = t
            if "weights" in t:
                allcols = tp.columns() + c
                allx = np.concatenate((x[r.ts.RULES.index(key)], y), axis=1)
                t = r.sc.pr.price(allx, allcols, ids, list(range(826, len(allcols))))
                trials[f"{e}-joint"] = t
            print(
                key,
                e,
                t.get("maximum"),
                len(t.get("edges", [])),
                len(t.get("weights", [])),
                flush=True,
            )
    save(out, jsonable(info))


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "source", "beam", "nodes", "score", "audit", "out"):
        a.add_argument(k, type=Path)
    study(**vars(a.parse_args()))
