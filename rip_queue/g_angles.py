"""Which of the failures of all seven frozen distributions survive reweighting?"""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import g_scale as g, g_integer
from .data import save, sha
from .g_return import jsonable

cb, pb, ROOT = g.cb, g.big.b.pb, g.ROOT


def three(label):
    src, *terms = label.split(":")[0].split("/")
    return (
        src in ("atom-A4", "atom-H4")
        and len(terms) == 1
        and terms[0] in ("0", "46", "65")
    )


def study():
    arch = cb.tx.Archive()
    data, l, a, b, meta = g.setup("full", arch)
    out = dict(**meta, code=sha(__file__), protocol=sha(ROOT / "angles.md"), tests={})
    path = ROOT / "angles.json"
    seed = set(arch.index) | {i for i, w in g.tab.rec.frozen()[g.tab.rec.COMMON]["mix"]}
    original = np.arange(len(l)) < 3436
    use = original & g.pick(l, 1718, "absent", "none")
    extra = np.array([three(k) for k in l])
    assert use.sum() == 3392 and extra.sum() == 12
    both = use | extra
    t = g.proof(data, l[both], a[both], b[both], arch, sorted(seed))
    t["labels"] = l[both]
    if "trial" in t:
        t["exact"] = g_integer.feasible(data, t)
        seed.update(i for i, w in t["trial"])
    else:
        t["exact"] = g_integer.witness(data, t["dual"])
    out["three"] = t
    print("both", t["exact"], flush=True)
    save(path, jsonable(out))

    for k in ("atom-A4", "atom-H4"):
        y = data[k][0][:, 65]
        for n, mode in ((1718, "absent"), (694, "absent"), (1718, "relative")):
            sel = original & g.pick(l, n, mode, "none")
            r = pb.optimum(l[sel], a[sel], b[sel], y, -1, sorted(seed))
            r["lower"] = pb.ceiling(data, r["dual"], y, -1)
            if abs(r["lower"] - r["estimate"]) > 1.0e-7:
                raise ArithmeticError("Unverified bound")
            seed.update(i for i, w in r["trial"])
            key = f"{k}/{n}/{mode}"
            out["tests"][key] = r
            print(key, r["lower"], r["estimate"], flush=True)
            save(path, jsonable(out))
            if n == 1718 and mode == "absent" and r["lower"] <= 1.71:
                break


if __name__ == "__main__":
    study()
