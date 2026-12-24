"""Combine the middle-angle constraints with both headline angles and Williams Q."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import kinetic_mixture as km
from .data import save, sha
from .g_return import jsonable

kp = km.kp
ds = kp.ds


def pooled(ids, counts, weights):
    total = 0.0
    for i, w in weights:
        pos = np.searchsorted(ids, i)
        if pos == len(ids) or ids[pos] != i or w < 0:
            raise ValueError("Invalid mixture")
        total += w * counts[pos]
    if abs(sum(w for _, w in weights) - 1) > 1e-10:
        raise ArithmeticError("Invalid probabilities")
    return total


def trial(nodes, counts, extra, panel, out):
    info, ids, a, ctrl, rate, rms, trained = km.load(nodes, counts, extra)
    report = json.loads(panel.read_bytes())
    if report["digest"] != info["digest"] or report["code"] != info["code"]:
        raise ValueError("Library changed")
    result = dict(panel=sha(panel), code=sha(__file__), mixtures={})
    labels = []
    for n, e in km.OLD:
        for j, r in enumerate(ds.rows()[str(e)][: ds.et.search.SIZES[e]]):
            labels.append((e, n, j, r))

    def attempt(name, indices, targets=(34, 36), widths=(0,), more=(), split=False):
        rows = []
        data = []
        mask = km.family(ids, 2, report["zero"]) if split else np.ones(len(ids), bool)
        for w in widths:
            for n in targets:
                c = a[:, w, int(n == 36)]
                for k in indices:
                    if k == "contrast":
                        q, r = km.contrast(c[:, [96, 99]]), km.BAND
                    else:
                        q, r = c[:, k], km.ROWS[k]
                    rows.append((km.ks.WIDTHS[w], n, k, r))
                    data.append(q[mask])
        for k, (e, n, j, r) in enumerate(labels):
            if n in targets and e in more and (e == 100 or r["priority"]):
                v = ctrl[mask, k]
                rows.append((e, n, j, r))
                data.append(np.column_stack((v, np.ones_like(v))))
        block = np.stack(data, axis=1)
        del data
        s = km.decide(block, rows, ids[mask])
        if "weights" in s:
            z = pooled(ids, a, s["weights"])
            t = pooled(ids, ctrl, s["weights"])
            y = z[..., 0] / z[..., 1]
            s.update(
                angular=z,
                other=t,
                passes=(abs(ds.et.signed(km.ROWS, y)[..., km.ALL]) <= 1).sum(axis=-1),
            )
        result["mixtures"][name] = s
        print(
            name,
            len(s.get("weights", [])),
            s.get("maximum"),
            s.get("passes"),
            flush=True,
        )
        save(out, jsonable(result))
        return "weights" in s

    gate = [*kp.db.ROWS, "contrast", 96, 68]
    full = gate + [105]
    allwidths = (0, 1, 2)
    if attempt("joint-Q", full):
        attempt("split-Q", full, widths=allwidths, more=(100, 50), split=True)
        if attempt("joint-Q-stable", full, widths=allwidths, more=(100, 50)):
            attempt("joint-Q-54", full, widths=allwidths, more=(100, 50, 54))
    for n in (34, 36):
        attempt(f"joint-Q-{n}", full, (n,))
    attempt("split-54", gate, widths=allwidths, more=(100, 50, 54), split=True)
    attempt("joint-Q-70", full + [99])
    attempt("joint-Q-plus", full + [99, 43, 104, 52, 87])
    # Is the 45-row failure already forced by the eight normalized yields alone?
    light = list(range(96, 104))
    if attempt("normalized", light):
        attempt("normalized-and-Q", light + [105])
    attempt("normalized-and-populations", light + [52, 54, 87])
    attempt("normalized-and-ratios", light + list(range(59, 68)))
    for n in (34, 36):
        attempt(f"normalized-{n}", light, (n,))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("nodes", "counts", "extra", "panel", "out"):
        p.add_argument(name, type=Path)
    trial(**vars(p.parse_args()))
