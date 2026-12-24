"""One fixed calibration for the full angular panel, the third shell and elastic controls."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
import numpy as np
from . import (
    packet_study as st,
    packet_screen as scan,
    two_source as ts,
    two_train as tr,
)
from .data import save, sha
from .g_return import jsonable


def evaluate(d, spec, third=False, factory=ts.Bank):
    ids, law = spec[:, :2].astype(int).T
    keys, index = np.unique(ids, return_inverse=True)
    bank = factory(d.packets, keys)
    read = st.Readout(bank, d)
    td = st.Third(bank, d.n) if third else None
    elastic = np.array([col[:, 0] for _, k, _, col in d.modes if k == 0])
    counts, thirds = [], []
    defect = 0.0
    for i in range(0, len(ids), 256):
        sl = slice(i, i + 256)
        z = bank.change(index[sl], law[sl], spec[sl, 2])
        err = abs(bank.initial + bank.ground) ** 2 - abs(bank.initial) ** 2
        err += np.add.reduceat(
            abs(bank.b + z) ** 2 - abs(bank.b) ** 2, bank.offsets[:-1], axis=2
        )
        defect = max(defect, np.max(abs(err)))
        y = read.counts(z[:, :, read.keep])
        if d.e == 100:
            amp = d.base[:, 0] + (bank.ground @ elastic).transpose(0, 2, 1)
            y[:, 25:, 0] = ((abs(amp) ** 2 @ st.WEIGHT) * d.speed[:, 0])[
                :, d.det.ix[0][25:]
            ]
        counts.append(y)
        if third:
            thirds.append(td(z))
    if defect > 1.0e-8:
        raise ArithmeticError("Unbalanced wave")
    return dict(
        counts=np.concatenate(counts),
        third=np.concatenate(thirds) if third else np.empty((len(spec), 0)),
        defect=defect,
        reciprocity=bank.reciprocity,
    )


def probe(n, y):
    # Return the fixed separating expression in the previous five-angle check.
    floor, weights = {
        "34": (0.24914, [1.4950695754, 26.6630494342, 21.9466835039, 98.6976365489]),
        "36": (0.24085, [1.9642169220, 33.0003871885, 37.3239746665, 95.5732210626]),
    }[n]
    v = floor * y[:, 46, 1] - y[:, 46, 0]
    for j, w in zip((96, 98, 99, 102), weights, strict=True):
        side = "lower" if j == 96 else "upper"
        v += (
            w
            * (1 if j == 96 else -1)
            * (y[:, j, 0] - st.h.km.ROWS[j][side] * y[:, j, 1])
        )
    return v


def survey(
    root, spec, m, identity, factory=ts.Bank, names=(*scan.NAMES, "34-100", "36-100")
):
    out = root / "nominal"
    out.mkdir(exist_ok=True, parents=True)
    file = out / "manifest.json"
    meta = dict(code=sha(__file__), identity=identity, files={})
    if file.exists():
        last = json.loads(file.read_bytes())
        if last["code"] != meta["code"] or last["identity"] != identity:
            raise ValueError("Different model")
        meta = last
    for name in names:
        f = out / (name + ".npz")
        if name in meta["files"] and f.exists() and sha(f) == meta["files"][name]:
            continue
        parent = name in ("34", "36")
        d = st.detector(m, name + "-54.4" if parent else name)
        rec = evaluate(d, spec, parent, factory)
        y = rec["counts"]
        if name == "34-100":
            err = 2 * st.p.ds.et.signed(m.rows["100"][:25], y[:, :25, 0])
            np.testing.assert_allclose(
                np.sqrt((err**2).mean(axis=1)), spec[:, 3], atol=2.0e-10, rtol=0.0
            )
        if parent:
            v = probe(name, y)
            print("price", name, len(v), sum(v > 0), v.max(), flush=True)
        np.savez(f, spec=spec, **rec)
        meta["files"][name] = sha(f)
        save(file, meta)
        print(name, rec["defect"], rec["reciprocity"], flush=True)


def read(root=tr.ROOT, names=scan.NAMES):
    out = root / "nominal"
    info = json.loads((out / "manifest.json").read_bytes())
    if info["code"] != sha(__file__):
        raise ValueError("Changed panel")
    spec = None
    data = {}
    for name in names:
        path = out / (name + ".npz")
        if sha(path) != info["files"][name]:
            raise ValueError("Changed results")
        with np.load(path) as a:
            if spec is not None:
                np.testing.assert_array_equal(spec, a["spec"])
            spec = a["spec"]
            data[name] = (a["counts"], a["third"])
    return spec, data


if __name__ == "__main__":
    survey(tr.ROOT, tr.specs(), st.p.ds.sw.Model(st.h.LIVE), tr.calibration_identity())
