"""Transfer the finite-source model on all detector panels and beam checks."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import sys
import json
import numpy as np
from . import finite_train as ft, two_joint as tj
from .data import save, sha

st = ft.st
tp = tj.tp
tc = tj.tc


def spin_pair(m, key, waves, spec, factory):
    """Sum the positive-energy probabilities per partial wave before angular weights."""
    ids, laws = spec[:, :2].astype(int).T
    keys, index = np.unique(ids, return_inverse=True)
    bank = factory(waves, keys)
    energy = m.beams[key][1]
    weight = np.pi * (2 * np.arange(113) + 1) * ft.fs.es.HARTREE / (2 * energy)
    ion = np.array(m.ions[key]["ion"])
    ix = np.concatenate(
        [w["orbitals"][w["labels"][1:, 0], 2] > 0 for w in waves.values()]
    )
    take = np.flatnonzero(ix)
    j = np.repeat(list(waves), np.diff(bank.offsets))[take]
    baseline = abs(bank.b[:, take]) ** 2
    alt = ion.copy()
    for k in waves:
        alt[k] = baseline[:, j == k].sum(axis=1)
    if key != "36-147":
        np.testing.assert_allclose(ion, alt, rtol=0.0, atol=1.0e-8)
        ion = alt
    ref = weight @ np.stack([ion, alt])
    out = []
    for i in range(0, len(ids), 256):
        sl = slice(i, i + 256)
        z = bank.change(index[sl], laws[sl], spec[sl, 2], take)
        diff = (abs(bank.b[:, take] + z) ** 2 - baseline) @ weight[j]
        out.append(ref + diff[:, None, :])
    return np.concatenate(out)


def study(m, kind, width):
    root = ft.folder(kind, width)
    spec = ft.specs(kind, width)
    factory = ft.fs.bank(kind, ft.fs.WIDTHS[width])
    tp.survey(root, spec, m, ft.identity(kind, width), factory)
    _, data = tp.read(root, ("34", "36", "34-100", "36-100"))
    out = root / "controls"
    out.mkdir(exist_ok=True, parents=True)
    file = out / "manifest.json"
    meta = dict(
        code=sha(__file__), source=sha(root / "nominal/manifest.json"), files={}
    )
    if file.exists():
        t = json.loads(file.read_bytes())
        if any(t[k] != meta[k] for k in ("code", "source")):
            raise ValueError("Obsolete controls")
        meta = t

    def saved(name):
        f = out / (name + ".npy")
        return name in meta["files"] and f.is_file() and sha(f) == meta["files"][name]

    def store(name, y):
        f = out / (name + ".npy")
        np.save(f, y)
        meta["files"][name] = sha(f)
        save(file, meta)
        print(kind, width, name, y.shape, flush=True)

    for k in tc.pc.KEYS:
        if not saved(k):
            store(
                k,
                (
                    data[k][0]
                    if k in data
                    else tp.evaluate(st.detector(m, k), spec, factory=factory)["counts"]
                ),
            )
    for h in (0.01, 0.025):
        for n in (34, 36):
            k = f"{n}-{h:g}"
            if not saved(k):
                y = [
                    tp.evaluate(tc.off(m, n, v), spec, factory=factory)["counts"]
                    for v in (-h, h)
                ]
                store(k, (y[0] + 2 * data[str(n)][0] + y[1]) / 4)
    beams = []
    for n, e in tc.fs.fm.spin.KEYS:
        k = f"{n}-{e}"
        if not saved(k):
            waves = st.p.fa.pool.pb.packets(
                st.h.LIVE, st.h.EXTRA, n, e, st.p.fa.pool.WIDE
            )
            store(k, spin_pair(m, k, waves, spec, factory))
        beams.append(np.load(out / (k + ".npy")))
    pairs = np.stack(beams, axis=1)
    for i, k in enumerate(("spin", "spin-alt")):
        store(k, tc.fs.table(pairs[:, :, i]))


def read(kind, width, keys=tj.KEYS):
    root = ft.folder(kind, width)
    spec, data = tp.read(root)
    info = json.loads((root / "nominal/manifest.json").read_bytes())
    if info["identity"] != ft.identity(kind, width):
        raise ValueError("Altered radial model")
    np.testing.assert_array_equal(spec, ft.specs(kind, width))
    meta = json.loads((root / "controls/manifest.json").read_bytes())
    if meta["source"] != sha(root / "nominal/manifest.json") or meta["code"] != sha(
        __file__
    ):
        raise ValueError("Obsolete controls")
    for k in keys:
        data[k] = (tj.array(root / "controls" / (k + ".npy"), meta["files"][k]), None)
    return spec, data


if __name__ == "__main__":
    model = st.p.ds.sw.Model(st.h.LIVE)
    for kind, width in ft.OPTIONS:
        if len(sys.argv) == 1 or ft.folder(kind, width).name in sys.argv[1:]:
            study(model, kind, width)
