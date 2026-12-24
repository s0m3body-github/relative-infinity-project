"""How much 20 degree intensity can be supplied under two optional backward limits?"""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import sys
import numpy as np
from . import bridge_bounds as b
from .g_return import jsonable
from .data import save, sha

cb, ROOT = b.cb, b.ROOT


def constraints(key, angles):
    if any(t not in (100, 140) for t in angles):
        raise ValueError("Unexpected limit")
    return [f"{key}/{102 if t==100 else 104}:upper" for t in angles]


def study(key):
    arch = cb.tx.Archive()
    data, labels, a, scale, _, _, docs = cb.assemble(arch)
    if key == "36-p2-toggle":
        files = b.inputs(data)
    else:
        from . import bridge_expanded as big

        files = big.inputs(data)
    y = data[key][0][:, 96]
    l, extra, ss = cb.tj.scan.build({key: data[key]})
    without = np.char.find(labels, "/105:") >= 0
    a[without] = 1.0
    prior = ROOT / "bounds.json"
    seed = [i for i, w in b.read(prior)["tests"]["A/merged"]["trial"]] + arch.index
    result = dict(
        code=sha(__file__), docs=docs, files=files, source=sha(prior), tests={}
    )
    path = ROOT / f"angles-{key}.json"
    for h in [(), (100,), (140,), (100, 140)]:
        picks = [l.index(k) for k in constraints(key, h)]
        assert all(ss[i] == 0 for i in picks)
        name = str(h)
        # Reuse two dropped Q rows as temporary slots to avoid copying 5 GB.
        swap = np.flatnonzero(without)[: len(h)]
        a[swap] = extra[picks]
        keys = labels.copy()
        for i, j in zip(swap, picks):
            if len(l[j]) > keys.dtype.itemsize // 4:
                keys = keys.astype("U80")
            keys[i] = l[j]
        if h:
            t = cb.game(a, scale, seed, np.ones(a.shape[1], bool))
            if "trial" not in t:
                t["dual"] = [(keys[i], w) for i, w in t["dual"]]
                if any("/105:" in k for k, w in t["dual"]):
                    raise ArithmeticError("Unexpected Q")
                t["proof"] = cb.proof(
                    data, t["dual"], np.ones(a.shape[1], bool), arch, None, "absent"
                )
                result["tests"][name] = t
                print(name, "infeasible", t["proof"]["maximum"], flush=True)
                save(path, jsonable(result))
                a[swap] = 1.0
                continue
            seed = sorted(set(seed) | {i for i, w in t["trial"]})
        t = b.pb.optimum(keys, a, scale, y, 1, seed)
        if any("/105:" in k for k, w in t["dual"]):
            raise ArithmeticError("Unexpected Q")
        t["bound"] = b.pb.ceiling(data, t["dual"], y, 1)
        if abs(t["bound"] - t["estimate"]) > 1.0e-7:
            raise ArithmeticError("Inconclusive price")
        t["integer"] = b.ci.verify(
            data, t["dual"], key, 96, np.ceil(t["bound"] * 1.0e8) / 1.0e8
        )
        seed = sorted(set(seed) | {i for i, w in t["trial"]})
        result["tests"][name] = t
        print(name, t["bound"], t["estimate"], flush=True)
        save(path, jsonable(result))
        a[swap] = 1.0


if __name__ == "__main__":
    study(sys.argv[1] if len(sys.argv) > 1 else "36-p2-toggle")
