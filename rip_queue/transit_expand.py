"""Reopen the nominal low-energy comparison on all eligible coherent launches."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import transit_low as lo
from .data import save, sha
from .g_return import jsonable

tp = lo.tp
ga = tp.ga


def selection(key):
    cols = ga.columns() + lo.columns(16.5) + lo.columns(30)
    idx = ga.use(cols, key)
    return [cols[i] for i in idx], idx


def study(folder, extra, nodes, source, controls, price, low, out):
    info, ids, x = ga.read(folder, extra, nodes, source, controls, price)
    pick = tp.st.pair.pick(ids, lo.r.ts.FAMILIES[1:])
    ids, x = ids[pick], x[pick]
    base = ids[ids < tp.STRIDE]
    np.testing.assert_array_equal(
        ids, np.concatenate([base + f * tp.STRIDE for f in lo.r.ts.FAMILIES])
    )
    if len(base) != 11772:
        raise ValueError("Unexpected active set")
    prior = json.loads(low.read_bytes())
    if prior["code"] != sha(lo.__file__):
        raise ValueError("Changed low-energy detector")
    cols = selection("all")[0]
    info.update(
        expand=sha(__file__),
        low=sha(low),
        columns=[t[:3] for t in cols],
        cases={},
        size=len(ids),
        sources={},
        defect_low=0.0,
    )
    data = np.empty((len(ids), 654, 2))
    data[:, :570] = x
    del x
    pos = 570
    for e in (16.5, 30):
        rows = tp.gp.ds.rows()[str(e)]
        pick = [j for j, t in enumerate(rows) if t["priority"]]
        for n in (34, 36):
            d = lo.Low(folder, extra, n, e)
            for j in d.packets:
                p = (
                    folder if j in lo.p.fa.ar.laws.SECTORS else extra
                ) / lo.p.fa.ar.a.name(n, e, j)
                info["sources"][p.name] = sha(p)
            dest = data[:, pos : pos + len(pick)].reshape(5, len(base), len(pick), 2)
            for i, shape in enumerate(tp.rp.SHAPES):
                start, stop = np.searchsorted(base, [i * 192, (i + 1) * 192])
                if start == stop:
                    continue
                laws = base[start:stop] % 192
                with np.load(source / f"{i:03d}.npz", allow_pickle=False) as rec:
                    rates = rec["rate"][laws]
                offsets, w = tp.gp.plan(shape)
                w = w[list(lo.r.ts.FAMILIES)]
                use = w.sum(axis=0) > 0
                value, err = tp.gp.readout(
                    d, shape, laws, rates, offsets[use], w[:, use]
                )
                dest[:, start:stop] = value[:, :, pick]
                info["defect_low"] = max(err, info["defect_low"])
            if not np.isfinite(dest).all() or dest[..., 1].min() <= 0:
                raise ArithmeticError("Invalid counts")
            pos += len(pick)
            print(n, e, info["defect_low"], flush=True)
    for e, start, stop in [(16.5, 570, 630), (30, 630, 654)]:
        v = prior["cases"]["coherent"][f"{e}-only"]
        signed = tp.errors(
            lo.r.project(data[:, start:stop], ids, v["weights"]), cols[start:stop]
        )
        np.testing.assert_allclose(signed, v["signed"], atol=2e-7, rtol=0.0)
    for mode in ("nominal", "ten", "all"):
        cut, idx = selection(mode)
        start = ga.pr.seed(cut) + [j for j, t in enumerate(cut) if t[0] in (16.5, 30)]
        t = ga.pr.price(data[:, idx], cut, ids, start)
        info["cases"][mode] = t
        if "weights" in t:
            t["every_signed"] = tp.errors(lo.r.project(data, ids, t["weights"]), cols)
        print(mode, len(t.get("weights", [])), t.get("maximum"), flush=True)
        save(out, jsonable(info))
        if "maximum" in t:
            break


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "nodes", "source", "controls", "price", "low", "out"):
        p.add_argument(k, type=Path)
    study(**vars(p.parse_args()))
