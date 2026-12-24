"""Reapply the calibrated two-mode interaction at every comparison energy."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
import numpy as np
from . import (
    packet_study as st,
    packet_controls as pc,
    two_panel as tp,
    two_source as ts,
)
from . import flight_scores as fs
from .data import save, sha
from .g_return import jsonable


def pairs(m, key, waves, spec):
    e = m.beams[key][1]
    shapes, law = spec[:, :2].astype(int).T
    ids, ix = np.unique(shapes, return_inverse=True)
    bank = ts.Bank(waves, ids)
    weight = np.pi * (2 * np.arange(113) + 1) * ts.es.HARTREE / (2 * e)
    ion = np.array(m.ions[key]["ion"])
    alt = ion.copy()
    mask = np.concatenate(
        [w["orbitals"][w["labels"][1:, 0], 2] > 0 for w in waves.values()]
    )
    select = np.flatnonzero(mask)
    blocks = np.array(list(waves))[bank.block[select]]
    base = abs(bank.b[:, select]) ** 2
    for j in waves:
        alt[j] = base[:, blocks == j].sum(axis=1)
    if key != "36-147":
        np.testing.assert_allclose(alt, ion, atol=1.0e-8, rtol=0.0)
        ion = alt
    baseline = weight @ np.stack([ion, alt])
    out = []
    for k in range(0, len(ix), 256):
        s = slice(k, k + 256)
        z = bank.change(ix[s], law[s], spec[s, 2], select)
        diff = (abs(z + bank.b[:, select]) ** 2 - base) @ weight[blocks]
        out.append(baseline + diff[:, None, :])
    return np.concatenate(out)


def off(m, n, delta):
    e = round(54.4 + delta, 3)
    det = m.beams[f"{n}-54.4"][-1]
    raw = st.p.fa.pool.ab.orbital_shape.raw_target(n, e, st.h.LIVE.parent / "beam")
    waves = st.p.fa.pool.pb.packets(st.h.EXTRA, st.h.EXTRA, n, e, st.p.fa.pool.WIDE)
    return st.p.fa.Direct(n, e, waves, det, raw)


def study(root):
    m = st.p.ds.sw.Model(st.h.LIVE)
    spec, data = tp.read(root, ("34", "36", "34-100", "36-100"))
    out = root / "controls"
    out.mkdir(exist_ok=True, parents=True)
    file = out / "manifest.json"
    meta = dict(code=sha(__file__), input=sha(root / "nominal/manifest.json"), files={})
    if file.exists():
        t = json.loads(file.read_bytes())
        if t["input"] != meta["input"] or t["code"] != meta["code"]:
            raise ValueError("Inputs changed")
        meta = t

    def saved(name):
        f = out / (name + ".npy")
        return name in meta["files"] and f.exists() and sha(f) == meta["files"][name]

    def store(name, y):
        f = out / (name + ".npy")
        np.save(f, y)
        meta["files"][name] = sha(f)
        save(file, meta)
        print(name, y.shape, flush=True)

    for k in pc.KEYS:
        if not saved(k):
            store(
                k,
                (
                    data[k][0]
                    if k in data
                    else tp.evaluate(st.detector(m, k), spec)["counts"]
                ),
            )
    for n, e in fs.fm.spin.KEYS:
        k = f"{n}-{e}"
        if saved(k):
            continue
        waves = st.p.fa.pool.pb.packets(st.h.LIVE, st.h.EXTRA, n, e, st.p.fa.pool.WIDE)
        store(k, pairs(m, k, waves, spec))
    v = np.stack([np.load(out / f"{n}-{e}.npy") for n, e in fs.fm.spin.KEYS], axis=1)
    store("spin", fs.table(v[:, :, 0]))
    store("spin-alt", fs.table(v[:, :, 1]))
    for h in (0.01, 0.025):
        for n in (34, 36):
            k = f"{n}-{h:g}"
            if saved(k):
                continue
            a, b = [tp.evaluate(off(m, n, v), spec)["counts"] for v in (-h, h)]
            store(k, (a + 2 * data[str(n)][0] + b) / 4)


if __name__ == "__main__":
    study(tp.tr.ROOT)
