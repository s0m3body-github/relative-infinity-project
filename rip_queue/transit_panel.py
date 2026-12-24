"""Finite response on the frozen 45 encounters, with complete angular and spin controls."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import geometry_stress as st
from . import transit_rule as tr
from .g_return import jsonable
from .data import save, sha

ga = st.ga
fs = ga.gc.fs
gp = tr.gp
rp = gp.rp
fm = gp.fm
ROOT = gp.ROOT.parent
FIT = ROOT / "hydrogen-geometry-stress.json"
CHECK = ROOT / "hydrogen-geometry-compare.json"
STRIDE = ga.pr.STRIDE
ENERGIES = (54.3944, 54.3943)


def components():
    return json.loads(FIT.read_bytes())["cases"]["extent"]["weights"]


def columns():
    return st.columns() + [
        (ENERGIES[1], n, j, fs.km.ROWS[j]) for n in fm.BOTH for j in fs.km.ALL
    ]


def init(folder, extra, source, beam):
    global fresh
    fm.init(folder, extra, source)
    fresh = {(n, e): st.Offset(beam, n, e) for n in fm.BOTH for e in ENERGIES}


def panel(nom, off, test, pairs):
    angular = []
    for n in fm.BOTH:
        c = nom[n, 54.4]
        angular.append(
            np.stack(
                [c, *[fm.rb.fold(off[n, -h], c, off[n, h]) for h in fm.WIDTHS]], axis=-3
            )
        )
    a = np.stack(angular, axis=-3)
    other = np.concatenate([nom[k] for k in fs.km.OLD], axis=-1)
    ctrl = ga.gc.select(other, pairs)
    central = a[..., :3, :, fs.km.ALL, :].reshape(*a.shape[:-4], 384, 2)
    v = other[
        ..., [j for j, t in enumerate(fs.labels()) if t[0] == 54 and fs.control(t)]
    ]
    x = np.concatenate(
        [
            central,
            np.stack((v, np.ones_like(v)), axis=-1),
            ctrl,
            *[test[n, e][..., fs.km.ALL, :] for e in ENERGIES for n in fm.BOTH],
        ],
        axis=-2,
    )
    if x.shape[-2:] != (826, 2) or not np.isfinite(x).all() or np.min(x[..., 1]) <= 0:
        raise ArithmeticError("Invalid readout")
    return x, a, other


def read(shape, laws, rates, x, weights, keys):
    worst = 0.0

    def get(d, spin=False):
        nonlocal worst
        z, err = tr.evaluate(d, shape, laws, rates, x, keys, spin)
        worst = max(worst, err)
        return np.einsum("fx,klx...->kfl...", weights, z, optimize=True)

    nom = {k: get(d) for k, d in fm.targets.items()}
    off = {k: get(d) for k, d in fm.offsets.items()}
    test = {k: get(d) for k, d in fresh.items()}
    pairs = np.stack([get(fm.spin.targets[k], True) for k in fm.spin.KEYS], axis=-2)
    data, ang, other = panel(nom, off, test, pairs)
    return data, ang, other, pairs, worst


def errors(x, cols):
    return gp.ds.et.signed([v[-1] for v in cols], x[..., 0] / x[..., 1])


def study(folder, extra, source, beam, out):
    info = dict(
        code=sha(__file__),
        law=sha(tr.__file__),
        fit=sha(FIT),
        check=sha(CHECK),
        inputs=fm.stamp(folder, extra),
        rates={},
        cases={},
    )
    check = json.loads(CHECK.read_bytes())["points"]
    for k, t in check.items():
        for j, h in t["inputs"].items():
            if sha(st.gd.expected(beam, t["n"], t["energy"], int(j))) != h:
                raise ValueError("Fresh beam changed")
    init(folder, extra, source, beam)
    parts = []
    worst = 0.0
    cols = columns()
    info.update(columns=[t[:3] for t in cols])
    for ix, (index, mass) in enumerate(components()):
        f, k = divmod(index, STRIDE)
        i, l = divmod(k, 192)
        shape = rp.SHAPES[i]
        path = source / f"{i:03d}.npz"
        info["rates"][path.name] = sha(path)
        with np.load(path, allow_pickle=False) as rec:
            if (
                json.loads(str(rec["inputs"])) != fm.spin.reference
                or info["rates"][path.name] != check["36-54.3943"]["rates"][path.name]
            ):
                raise ValueError("Calibration changed")
            rates = rec["rate"][[l]]
        x, w = gp.plan(shape)
        use = w[f] > 0
        *values, err = read(
            shape, np.array([l]), rates, x[use], w[f : f + 1, use], tr.RULES
        )
        parts.append([v[:, 0, 0] for v in values])
        worst = max(worst, err)
        if ix % 5 == 4:
            print(ix + 1, worst, flush=True)
    ids, mass = zip(*components())
    mats = [np.stack(v, axis=1) for v in zip(*parts, strict=True)]
    data, a, c, p = [np.einsum("i,ki...->k...", mass, v) for v in mats]
    signed = errors(data, cols)
    target = np.r_[
        json.loads(FIT.read_bytes())["cases"]["extent"]["full_signed"],
        *[
            np.array(check[f"{n}-54.3943"]["results"]["extent"]["signed"])[fs.km.ALL]
            for n in fm.BOTH
        ],
    ]
    info.update(defect=worst, replay=abs(signed[0] - target).max())
    np.testing.assert_allclose(signed[0], target, atol=2e-7, rtol=0.0)
    for k, key in enumerate(tr.RULES):
        v = fs.report(a[k], c[k], p[k])
        fresh_score = [sum(abs(y) <= 1) for y in signed[k, 570:].reshape(4, 64)]
        result = ga.pr.price(mats[0][k], cols, np.arange(len(ids)), ga.pr.seed(cols))
        info["cases"][key] = dict(
            report=v,
            signed=signed[k],
            counts=data[k],
            fresh=fresh_score,
            refit=result,
            fit_passes=sum(abs(signed[k, :698]) <= 1),
        )
        print(
            key,
            info["cases"][key]["fit_passes"],
            fresh_score,
            v["controls"],
            v["spin_passes"],
            result.get("maximum"),
            flush=True,
        )
    save(out, jsonable(info))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "source", "beam", "out"):
        parser.add_argument(k, type=Path)
    study(**vars(parser.parse_args()))
