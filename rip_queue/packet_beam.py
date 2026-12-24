"""Finite energy sensitivity at fixed nominal third-shell measurements."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
import numpy as np
from . import (
    packet_study as st,
    packet_limit as pl,
    packet_joint as joint,
    packet_screen as scan,
)
from .data import save, sha
from .g_return import jsonable


def at(root, m, n, delta, old):
    e = round(54.4 + delta, 3)
    det = m.beams[f"{n}-54.4"][-1]
    raw = st.p.fa.pool.ab.orbital_shape.raw_target(n, e, st.h.LIVE.parent / "beam")
    waves = st.p.fa.pool.pb.packets(st.h.EXTRA, st.h.EXTRA, n, e, st.p.fa.pool.WIDE)
    d = st.p.fa.Direct(n, e, waves, det, raw)
    prior = []
    for event in old:
        z, rel, _ = st.p.scatter(waves, *event)
        prior.append(d.counts(z, rel))
    arrays = [np.stack(prior)]
    for coupled, dir in [(False, root), (True, root / "coupled")]:
        with np.load(dir / "nominal/34.npz") as data:
            arrays.append(st.evaluate(d, data["spec"], coupled=coupled)["counts"])
    return np.concatenate(arrays)


def study(root):
    data = pl.pt.library(root)
    old, g = joint.original()
    replay = json.loads((root / "replay.json").read_bytes())
    m = st.p.ds.sw.Model(st.h.LIVE)
    report = dict(
        code=sha(__file__), source=sha(root / "replay.json"), files={}, tests={}
    )
    for width in (0.01, 0.025):
        for n in (34, 36):
            name = f"{n}-{width:g}"
            check = replay["results"]["widths"][name]
            left, right = [at(root, m, n, v, old) for v in (-width, width)]
            for k, y in [("left", left), ("right", right)]:
                np.testing.assert_allclose(
                    sum(w * y[i] for i, w, *_ in replay["mix"]),
                    check[k],
                    rtol=0.0,
                    atol=2.0e-9,
                )
            x = (left + 2 * data[str(n)][0] + right) / 4
            file = root / ("fold-" + name + ".npy")
            np.save(file, x)
            data[name] = (x, None)
            report["files"][name] = sha(file)
            print(name, flush=True)
    labels, a, b = scan.build(data)
    labels = np.array(labels)
    for k in ("0.01", "0.025", "both"):
        ix = np.array(
            [
                "/105:" not in s and (k == "both" or "-0." not in s or k + "/" in s)
                for s in labels
            ]
        )
        no_third = ix & (b == 0)
        t = scan.game(labels[no_third], a[no_third])
        if t["upper"] < 0:
            t["proof"] = pl.cert.certify(data, t["dual"], True)
        r = pl.solve(labels[ix], a[ix], b[ix], data)
        report["tests"][k] = dict(angular=t, with_third=r)
        print(
            k,
            t["lower"],
            t["upper"],
            r["upper"],
            r.get("minimum", {}).get("certified_minimum"),
            flush=True,
        )
        save(root / "beam.json", jsonable(report))


if __name__ == "__main__":
    study(st.ROOT)
