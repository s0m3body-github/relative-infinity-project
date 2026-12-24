"""Constrain the probability of renewing a record to be common to every encounter."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import coherence_score as cs
from .data import save, sha
from .g_return import jsonable


def mix(ids, x, points):
    if not 1 <= len(points) <= 2 or not all(0 <= p <= 1 for p in points):
        raise ValueError("Invalid renewal interval")
    names = [ids]
    values = [x[0]]
    for i in (2, 4, 6):
        for j, p in enumerate(points):
            names.append(ids + (i + j) * cs.STEP)
            values.append((1 - p) * x[i] + p * x[i + 1])
    return np.concatenate(names), np.concatenate(values)


def unroll(weights, p):
    return [
        (k + j * cs.STEP, w * v)
        for k, w in weights
        for j, v in enumerate([1.0] if k < cs.STEP else [1 - p, p])
        if v * w > 0
    ]


def study(folder, extra, source, beam, nodes, score, out):
    info, ids, x = cs.load(folder, extra, source, beam, nodes)
    ref = json.loads(score.read_bytes())
    if ref["digest"] != info["digest"] or ref["code"] != info["code"]:
        raise ValueError("Wrong scores")
    info = dict(
        code=sha(__file__), score=sha(score), intervals=[], attempts={}, unresolved=[]
    )
    cols, pick = cs.required("both")
    frozen = ref["cases"]["pooled"]["both"]["every_signed"]
    start = np.argsort(-abs(np.array(frozen)[pick]))[:80].tolist()
    base, v = cs.table(ids, x, cs.complement([1]))
    todo = [(0.0, 1.0)]
    while todo:
        lo, hi = todo.pop()
        mid = (lo + hi) / 2
        tests = []
        if hi - lo < 1.0:
            tests.append([lo, hi])
        tests.append([mid])
        for points in tests:
            names, y = mix(ids, x, points)
            t = cs.pr.price(y[:, pick], cols, names, start)
            print(points, t.get("maximum"), len(t.get("weights", [])), flush=True)
            if len(points) == 2:
                if "maximum" in t:
                    info["intervals"].append(dict(lo=lo, hi=hi, **t))
                    break
            else:
                info["attempts"][str(mid)] = t
                if "weights" in t:
                    w = unroll(t["weights"], mid)
                    z = cs.tp.errors(cs.r.project(v, base, w), cs.s.cols())
                    np.testing.assert_allclose(
                        z[pick], t["full_signed"], atol=2e-8, rtol=0.0
                    )
                    info["common"] = dict(fraction=mid, weights=w, signed=z)
                    todo.clear()
                elif hi - lo < 1.0e-5:
                    info["unresolved"].append([lo, hi])
                else:
                    todo.extend([(mid, hi), (lo, mid)])
        save(out, jsonable(info))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "source", "beam", "nodes", "score", "out"):
        p.add_argument(k, type=Path)
    study(**vars(p.parse_args()))
