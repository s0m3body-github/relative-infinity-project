"""Can the encounter select the type of continuum return without an extra fit?"""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import transit_pairs as a
from . import geometry_switch as gs
from .data import save, sha
from .g_return import jsonable

j = a.j
tp = j.tp
pr = j.sc.pr
OFFSET = 2 * 13 * tp.STRIDE


def flags(i):
    f, k = divmod(i, tp.STRIDE)
    return {**gs.features(k), **{tp.gp.FAMILIES[h]: f == h for h in j.r.ts.FAMILIES}}


def study(folder, extra, source, beam, nodes, pairs, out):
    info, ids, x = j.sc.load(folder, extra, source, beam, nodes)
    prior = json.loads(pairs.read_bytes())
    if info["digest"] != prior["digest"] or sha(a.__file__) != prior["code"]:
        raise ValueError("Changed inputs")
    cols, pick = a.nominal()
    info.update(
        code=sha(__file__),
        pairs=sha(pairs),
        cases={},
        columns=[v[:3] for v in cols],
        common={},
        intervals=[],
    )
    keys = ["coherent", "cell"]
    blocks = [x[[j.r.ts.RULES.index(k) for k in keys]]]
    for e in (16.5, 30):
        z, err = j.lo.data(folder, extra, source, e)
        rows = tp.gp.ds.rows()[str(e)]
        blocks.append(
            z[[j.lo.p.KEYS.index(k) for k in keys]][
                :, :, :, [i for i, t in enumerate(rows) if t["priority"]]
            ].reshape(2, len(ids), -1, 2)
        )
    left, right = np.concatenate(blocks, axis=2)[:, :, pick]
    start = pr.seed(cols) + [h for h, c in enumerate(cols) if c[0] in (16.5, 30)]

    def test(mat, names):
        order = np.argsort(names)
        return pr.price(mat[order], cols, names[order], start)

    table = [flags(k) for k in ids]
    for key in table[0]:
        for reverse in (False, True):
            take = np.array([v[key] != reverse for v in table])
            names = ids + OFFSET * take
            case = ("not-" if reverse else "") + key
            t = test(np.where(take[:, None, None], right, left), names)
            info["cases"][case] = t
            print(case, t.get("maximum"), len(t.get("weights", [])), flush=True)
    todo = [(0.0, 1.0)]
    while todo:
        lo, hi = todo.pop()
        mid = (lo + hi) / 2
        y = np.concatenate([gs.gs.interpolate(left, right, q) for q in (lo, hi)])
        v = test(y, np.r_[ids, ids + OFFSET])
        if "maximum" in v:
            info["intervals"].append(dict(lo=lo, hi=hi, **v))
        else:
            t = test(gs.gs.interpolate(left, right, mid), ids)
            info["common"][str(mid)] = t
            if "weights" in t:
                info["fraction"] = mid
                break
            if hi - lo < 1e-6 or len(info["common"]) > 128:
                raise ArithmeticError("Unresolved common fraction")
            todo.extend([(mid, hi), (lo, mid)])
    if "fraction" not in info:
        bounds = sorted((t["lo"], t["hi"]) for t in info["intervals"])
        if [t[0] for t in bounds] + [1.0] != [0.0] + [t[1] for t in bounds]:
            raise ArithmeticError("Uncovered probability")
    print("common", info.get("fraction"), len(info["intervals"]), flush=True)
    save(out, jsonable(info))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "source", "beam", "nodes", "pairs", "out"):
        p.add_argument(k, type=Path)
    study(**vars(p.parse_args()))
