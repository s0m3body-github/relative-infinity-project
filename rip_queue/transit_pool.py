"""Check whether coherent refits fail only because the selected library was small."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import transit_robust as r
from .data import save, sha
from .g_return import jsonable

tp = r.tp
gp = tp.gp
ga = tp.ga


def columns():
    return tp.columns() + [
        (f"{k}-{e}", n, j, tp.fs.km.ROWS[j]) for n, k, e in r.tests() for j in r.ALL
    ]


def study(folder, extra, nodes, source, controls, price, beam, refine, robust, out):
    info, ids, x = ga.read(folder, extra, nodes, source, controls, price)
    pick = tp.st.pair.pick(ids, r.ts.FAMILIES[1:])
    ids, x = ids[pick], x[pick]
    base = ids[ids < tp.STRIDE]
    np.testing.assert_array_equal(
        ids, np.concatenate([base + f * tp.STRIDE for f in r.ts.FAMILIES])
    )
    if len(base) != 11772:
        raise ValueError("Unexpected active set")
    cols = columns()
    prev = json.loads(robust.read_bytes())
    if prev["code"] != sha(r.__file__) or prev["columns"] != [
        list(c[:3]) for c in cols
    ]:
        raise ValueError("Changed test")
    data = np.empty((len(ids), len(cols), 2))
    data[:, :570] = x
    del x
    tests = [(n, "base", e) for e in tp.ENERGIES for n in tp.fm.BOTH] + r.tests()
    info.update(
        pool=sha(__file__),
        robust=sha(robust),
        columns=[c[:3] for c in cols],
        tests={},
        cases={},
        size=len(ids),
    )
    ref = json.loads(tp.CHECK.read_bytes())["points"]
    for t, (n, k, e) in enumerate(tests):
        d, src = r.load(beam, refine, n, k, e)
        if k == "base":
            expected = ref[f"{n}-{e}"]["inputs"]
        else:
            expected = prev["tests"][f"{n}-{k}-{e}"]["source"]
        if src != expected:
            raise ValueError("Changed orbital detector")
        pos = 570 + 64 * t
        dest = data[:, pos : pos + 64].reshape(len(r.ts.FAMILIES), len(base), 64, 2)
        worst = 0.0
        for i, shape in enumerate(gp.rp.SHAPES):
            first, last = np.searchsorted(base, [i * 192, (i + 1) * 192])
            if first == last:
                continue
            laws = base[first:last] % 192
            with np.load(source / f"{i:03d}.npz", allow_pickle=False) as rec:
                rates = rec["rate"][laws]
            offsets, w = gp.plan(shape)
            w = w[list(r.ts.FAMILIES)]
            use = w.sum(axis=0) > 0
            values, err = gp.readout(d, shape, laws, rates, offsets[use], w[:, use])
            dest[:, first:last] = values[:, :, r.ALL]
            worst = max(err, worst)
        if not np.isfinite(dest).all() or dest[..., 1].min() <= 0:
            raise ArithmeticError("Invalid counts")
        info["tests"][f"{n}-{k}-{e}"] = dict(source=src, defect=worst)
        print(n, k, e, worst, flush=True)
    z = tp.errors(r.project(data, ids, tp.components()), cols)
    np.testing.assert_allclose(
        z[:698],
        json.loads(tp.FIT.read_bytes())["cases"]["extent"]["full_signed"],
        rtol=0.0,
        atol=2e-7,
    )
    info["original"] = z
    start = ga.pr.seed(cols)
    for k, end in (("original", 826), ("p1", 1082), ("both", 1338)):
        v = ga.pr.price(data[:, :end], cols[:end], ids, start)
        info["cases"][k] = v
        if "weights" in v:
            v["every_signed"] = tp.errors(r.project(data, ids, v["weights"]), cols)
        print(k, v.get("maximum"), len(v.get("weights", [])), flush=True)
        save(out, jsonable(info))
        if "maximum" in v:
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
        "beam",
        "refine",
        "robust",
        "out",
    ):
        p.add_argument(k, type=Path)
    study(**vars(p.parse_args()))
