"""Require the complete angular panel, the calibration and held-out energies jointly."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from pathlib import Path
import json
import numpy as np
from . import resolved_score as rs
from .data import save, sha
from .g_return import jsonable

km = rs.km
ds = rs.ds
rp = rs.rp


def controls():
    rows = ds.rows()
    return [
        (e, n, j, r)
        for n, e in km.OLD
        for j, r in enumerate(rows[str(e)][: ds.et.search.SIZES[e]])
    ]


def keep(label, energies):
    e, n, j, row = label
    return e in energies and (e == 100 or row["priority"])


def pool(data, mix):
    if min(w for i, w in mix) < 0 or abs(sum(w for i, w in mix) - 1) > 1e-10:
        raise ValueError("Invalid probabilities")
    return sum(data[i] * w for i, w in mix)


def study(nodes, beam, extra, panel, out):
    info, rate, rms, angular, other = rs.load(nodes, beam, extra)
    report = json.loads(panel.read_bytes())
    if report["digest"] != info["digest"] or report["code"] != info["code"]:
        raise ValueError("Inconsistent library")
    result = dict(panel=sha(panel), code=sha(__file__), cases={})
    old = controls()
    zero = report["zero"]

    def test(name, sel, energies=(), widths=1, rows=km.ALL, targets=rs.BOTH):
        ids = np.union1d(
            zero, np.flatnonzero((rate > 0) & np.tile(sel, len(rp.SHAPES)))
        )
        labels = [
            (rs.ANG[k], n, j, km.ROWS[j])
            for k in range(widths)
            for n in targets
            for j in rows
        ]
        use = [
            i
            for i, label in enumerate(old)
            if keep(label, energies) and label[1] in targets
        ]
        labels.extend(old[i] for i in use)
        block = np.empty((len(ids), len(labels), 2))
        for j, (w, n, k, r) in enumerate(labels):
            if w in rs.ANG:
                block[:, j] = angular[ids, rs.ANG.index(w), int(n == 36), k]
            else:
                block[:, j, 0] = other[ids, use[j - len(labels) + len(use)]]
                block[:, j, 1] = 1.0
        t = km.decide(block, labels, ids)
        if "weights" in t:
            mix = t["weights"]
            a = pool(angular, mix)
            c = pool(other, mix)
            y = a[..., 0] / a[..., 1]
            err = ds.et.signed(km.ROWS, y)
            t.update(
                passes=(abs(err[..., km.ALL]) <= 1).sum(axis=-1),
                errors=err,
                other=ds.et.signed([r[-1] for r in old], c),
            )
        result["cases"][name] = t
        print(
            name,
            len(t.get("weights", [])),
            t.get("maximum"),
            t.get("passes"),
            flush=True,
        )
        save(out, jsonable(result))
        return "weights" in t

    control = (100, 50)
    full = (100, 50, 54)
    separate = rp.RESOLVED
    for name, sel in [("resolved", separate), ("combined", rp.IDS >= 0)]:
        test(name + "-control", sel, control)
        test(name + "-54", sel, full)
        test(name + "-50", sel, (50,))
        test(name + "-100", sel, (100,))
        for k in (2, 3, 4):
            test(f"{name}-width-{k}", sel, (), k)
            test(f"{name}-simultaneous-{k}", sel, full, k)
        test(name + "-wide-control", sel, control, 4)
        test(name + "-wide-middle", sel, full, 4, km.MID)
        test(name + "-wide-angles", sel, full, 4, [96, *rs.BACK, *rs.CORE, 105, 104])
        for n in rs.BOTH:
            test(f"{name}-{n}", sel, full, 4, targets=(n,))
    for name, sel in [(rp.NAMES[k], rp.MODE == k) for k in range(4)] + [
        ("exchange", rp.MODE > 0),
        ("no-phase-shift", rp.MODE < 3),
        ("sector", rp.LOCAL == 0),
        ("local", rp.LOCAL == 1),
        ("spin-blind", rp.SPIN == 0),
    ]:
        if test(name, separate & sel):
            test(name + "-54", separate & sel, full)
            test(name + "-wide", separate & sel, full, 4)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("nodes", "beam", "extra", "panel", "out"):
        parser.add_argument(name, type=Path)
    study(**vars(parser.parse_args()))
