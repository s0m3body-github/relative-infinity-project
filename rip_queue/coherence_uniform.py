"""Sensitivity of the exclusions to the unresolved-energy integration order."""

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


def margin(x, cols, edges):
    index = {t[:3]: j for j, t in enumerate(cols)}
    v = np.zeros(len(x))
    for e, n, i, side, w in edges:
        if not w >= 0 or side not in ("lower", "upper"):
            raise ValueError("Invalid edge")
        j = index[e, n, i]
        a, b = x[:, j].T
        v += w * (a - b * cols[j][-1][side]) * (1 if side == "lower" else -1)
    return v


def study(folder, extra, source, beam, work, out, orders):
    records = {}
    groups = cs.complement([1])
    c, pick = cs.required("nominal")
    info = dict(code=sha(__file__), records={}, transfer={}, checks={})
    for k in orders:
        f = work / f"score-{k}.json"
        data = json.loads(f.read_bytes())
        meta, ids, x = cs.load(folder, extra, source, beam, work / "nodes" / str(k))
        if meta["digest"] != data["digest"] or data["code"] != sha(cs.__file__):
            raise ValueError("Changed inputs")
        info["records"][k] = sha(f)
        names, v = cs.table(ids, x, groups)
        records[k] = v[:, pick]
        del x, v
        for key in orders:
            if key not in records:
                continue
            ref = json.loads((work / f"score-{key}.json").read_bytes())
            if "weights" in ref["cases"]["pooled"]["nominal"]:
                continue
            t = ref["cases"]["pooled"]["nominal"]
            a = margin(records[k], c, t["edges"])
            if key == k:
                np.testing.assert_allclose(max(a), t["maximum"], rtol=0.0, atol=1.0e-10)
            info["transfer"][f"{key}-{k}"] = dict(
                maximum=max(a), positive=sum(a > 0), nearest=names[np.argmax(a)]
            )
            print(key, k, max(a), sum(a > 0), flush=True)
    for i, k in enumerate(orders[1:]):
        levels = orders[i : i + 2]
        y = np.concatenate([records[r] for r in levels])
        q = np.r_[names, names + 8 * cs.STEP]
        start = cs.pr.seed(c) + [j for j, t in enumerate(c) if t[0] in (16.5, 30)]
        t = cs.pr.price(y, c, q, start)
        info["checks"]["-".join(map(str, levels))] = t
        print(levels, t.get("maximum"), len(t.get("weights", [])), flush=True)
        save(out, jsonable(info))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "source", "beam", "work", "out"):
        p.add_argument(k, type=Path)
    p.add_argument("orders", type=int, nargs="+")
    study(**vars(p.parse_args()))
