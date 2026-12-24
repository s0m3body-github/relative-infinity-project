"""Check common probabilities on the actual enlarged targets with all earlier controls."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import sys
import numpy as np
from . import bridge_expanded as big
from .g_return import jsonable
from .data import save, sha

b, cb, ROOT = big.b, big.cb, big.ROOT


def rows(labels, n, extra):
    if n not in (694, 950, 1718):
        raise ValueError(n)
    pos = np.arange(len(labels))
    use = (pos < 2 * max(n, 950)) | (pos >= 2 * 1718)
    if n == 694:
        use &= ~np.isin([k.split("/")[0] for k in labels], cb.tj.FOLDS)
    assert use.sum() == 2 * (n + 64 * extra)
    return use


def study(keys):
    arch = cb.tx.Archive()
    data, labels, a, scale, _, _, docs = cb.assemble(arch)
    files = big.inputs(data, keys)
    prior = ROOT / "bounds.json"
    seed = sorted(
        set(arch.index) | {i for i, w in b.read(prior)["tests"]["A/merged"]["trial"]}
    )
    path = ROOT / f"joint-{keys}.json"
    out = dict(code=sha(__file__), docs=docs, prior=sha(prior), files=files, tests={})
    extra, x, s = cb.tj.scan.build({k: data[k] for k in files})
    labels = np.r_[labels, np.array(extra)]
    a = np.vstack([a, x])
    scale = np.r_[scale, s]
    mask = np.ones(a.shape[1], bool)
    for n in (1718, 950, 694):
        use = rows(labels, n, len(files))
        for method in ("merged", "absent"):
            pick = use.copy()
            if method == "absent":
                pick &= np.char.find(labels, "/105:") < 0
            l = labels[pick]
            mat = a[pick]
            t = cb.game(mat, scale[pick], seed, mask)
            t["count"] = len(l) // 2
            if "trial" in t:
                i, v = zip(*t["trial"])
                if (
                    abs(sum(v) - 1) > 1.0e-10
                    or min(v) < 0
                    or not 0.75 <= t["level"] <= 1.25
                ):
                    raise ArithmeticError("Scale or probability")
                if min(mat[:, i] @ v + scale[pick] * t["level"]) <= 0:
                    raise ArithmeticError("Infeasible transfer")
                seed = sorted(set(seed) | set(i))
                t["scores"] = {
                    k: cb.p.st.h.read(sum(w * data[k][0][i] for i, w in t["trial"]))
                    for k in [*cb.p.NAMES, *files]
                }
            else:
                t["dual"] = [(l[i], w) for i, w in t["dual"]]
                if method == "absent" and any("/105:" in k for k, w in t["dual"]):
                    raise ArithmeticError("Q in proof")
                t["proof"] = cb.proof(data, t["dual"], mask, arch, None, "merged")
            tag = f"{n}/{method}"
            out["tests"][tag] = t
            print(
                keys,
                tag,
                t["count"],
                t.get("proof", {}).get("maximum"),
                t.get("level"),
                len(t.get("trial", [])),
                [k for k, w in t.get("dual", []) if k.startswith("target")],
                flush=True,
            )
            save(path, jsonable(out))
            del mat
            if method == "merged" and "trial" in t:
                return


if __name__ == "__main__":
    study(sys.argv[1])
