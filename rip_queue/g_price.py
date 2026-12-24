"""Restrict detector rows and stationary columns, then check every omitted one."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from fractions import Fraction
import numpy as np
from . import g_scale as g
from .data import save, sha
from .g_return import jsonable

cb, ROOT = g.cb, g.ROOT


def price(l, a, b, seed):
    scale = np.maximum(abs(b), np.max(abs(a), axis=1))
    ids = np.unique(seed)
    rows = np.argsort((a[:, ids].mean(axis=1) + b) / scale)[:80]
    rows = np.union1d(rows, np.flatnonzero(b > 0))
    for it in range(120):
        n = len(ids)
        r = cb.tj.scan.h.linprog(
            np.r_[np.zeros(n), 1.0],
            A_ub=-np.c_[a[np.ix_(rows, ids)], b[rows]] / scale[rows, None],
            b_ub=np.zeros(len(rows)),
            A_eq=[np.r_[np.ones(n), 0.0]],
            b_eq=[1.0],
            method="highs-ipm",
            options={
                "primal_feasibility_tolerance": 1.0e-9,
                "dual_feasibility_tolerance": 1.0e-9,
                "ipm_optimality_tolerance": 1.0e-10,
                "time_limit": 30.0,
            },
        )
        if not r.success:
            raise ArithmeticError(r.message)
        w = r.x[:-1]
        use = w > 0
        if w.min() < -1.0e-10 or abs(w[use].sum() - 1.0) > 1.0e-9:
            raise ArithmeticError("Invalid trial")
        margin = (a[:, ids[use]] @ w[use] + b * r.fun) / scale
        q = -r.ineqlin.marginals / scale[rows]
        used = q > 0
        scores = q[used] @ a[rows[used]]
        if margin.min() >= -1.0e-8 and scores.max() + r.fun < 1.0e-8:
            return dict(
                estimate=r.fun,
                iterations=it + 1,
                trial=list(zip(ids[use], w[use], strict=True)),
                dual=list(zip(l[rows[used]], q[used], strict=True)),
                tight=l[abs(margin) < 1.0e-7].tolist(),
            )
        if margin.min() < -1.0e-8:
            rows = np.union1d(rows, np.argsort(margin)[:24])
        if scores.max() + r.fun >= 1.0e-8:
            ids = np.union1d(ids, np.argsort(scores)[-16:])
    raise ArithmeticError("Incomplete pricing")


def minimum(data, l, a, b, seed):
    t = price(l, a, b, seed)
    v, c = cb.search.paths.upper(data, t["dual"], "merged")
    if c <= 0:
        raise ArithmeticError("Unexpected calibration sign")
    t["lower"] = np.nextafter(float(-Fraction(max(v)) / c), -np.inf)
    t["coefficient"] = str(c)
    if abs(t["lower"] - t["estimate"]) > 1.0e-7:
        raise ArithmeticError("No sharp bound")
    return t


def resume():
    arch = cb.tx.Archive()
    data, l, a, b, meta = g.setup("full", arch)
    path = ROOT / "scale-full.json"
    if path.exists():
        out = g.tab.rec.read(path)
        if out["files"] != meta["files"] or out["code"] != sha(g.__file__):
            raise ValueError("Invalid checkpoint")
    else:
        out = dict(
            **meta, code=sha(g.__file__), search=sha(ROOT / "search.md"), tests={}
        )
    out["pricing"] = sha(__file__)
    seed = set(arch.index) | {i for i, w in g.tab.rec.frozen()[g.tab.rec.COMMON]["mix"]}
    for n in (1718, 950, 694):
        for mode in (
            ("merged", "absent", "relative") if n == 1718 else ("merged", "absent")
        ):
            for extra in ("none", "all", "single"):
                key = f"{n}/{mode}/{extra}"
                use = g.pick(l, n, mode, extra)
                labels, s = l[use], b[use]
                t = out["tests"].get(key)
                if t is None:
                    t = g.proof(data, labels, a[use], s, arch, sorted(seed))
                    t.update(count=len(labels) // 2, labels=labels)
                    out["tests"][key] = t
                    save(path, jsonable(out))
                else:
                    assert list(labels) == t["labels"]
                seed.update(i for i, w in t.get("trial", []))
                print(
                    key,
                    t["count"],
                    t.get("proof", {}).get("maximum"),
                    t.get("level"),
                    flush=True,
                )
                if extra != "none" and "trial" in t:
                    if "minimum" not in t:
                        z = minimum(data, labels, a[use], s, sorted(seed))
                        t["minimum"] = z
                        save(path, jsonable(out))
                    print("minimum", t["minimum"]["lower"], flush=True)
                    seed.update(i for i, w in t["minimum"]["trial"])


if __name__ == "__main__":
    resume()
