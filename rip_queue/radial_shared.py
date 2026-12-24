"""Common-response inequalities from lower secants of the Bernstein coefficients."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from fractions import Fraction
import sys
import numpy as np
from . import radial_bound as b
from .data import save, sha
from .g_return import jsonable

ROOT, r, g = b.ROOT, b.r, b.g


def down(v):
    return np.nextafter(v, -np.inf)


def line(c, error):
    n = c.shape[1] - 1
    if n <= 0 or n & (n - 1):
        raise ValueError("A dyadic degree is required")
    x = down(c[:, 0] - error)
    slope = down(down(c[:, 1:] - c[:, :1]) * n / np.arange(1, n + 1)).min(axis=1)
    return np.column_stack([x, down(x + slope)])


def objective(v):
    return np.column_stack([v, np.ones(len(v))])


def search(data, l, a, q, ids, select, y):
    # Find a small nonnegative linear combination. Iteratively add the remaining
    # rows only when needed. The integer check covers all columns regardless.
    scale = np.maximum(abs(q), np.max(abs(a), axis=1))
    rows = np.flatnonzero(np.isin(l, list(select)))
    cols = np.array(sorted(ids))
    for it in range(120):
        res = g.cb.tj.scan.h.linprog(
            np.r_[y[cols, 0], 0.0],
            A_ub=-np.c_[a[np.ix_(rows, cols)], q[rows]] / scale[rows, None],
            b_ub=np.zeros(len(rows)),
            A_eq=[np.r_[np.ones(len(cols)), 0.0]],
            b_eq=[1.0],
            bounds=[(0, None)] * len(cols) + [(0.75, 1.25)],
            method="highs-ipm",
            options={
                "primal_feasibility_tolerance": 1.0e-9,
                "dual_feasibility_tolerance": 1.0e-9,
                "ipm_optimality_tolerance": 1.0e-11,
                "time_limit": 20.0,
            },
        )
        if not res.success:
            raise ArithmeticError(res.message)
        w = res.x[:-1]
        use = w > 0
        margin = (a[:, cols[use]] @ w[use] + q * res.x[-1]) / scale
        dual = -res.ineqlin.marginals / scale[rows]
        pos = dual > 0
        d = dual[pos]
        coef = d @ q[rows[pos]]
        score = y[:, 0] - d @ a[rows[pos]] - max(0.75 * coef, 1.25 * coef)
        if min(margin) >= -1.0e-8 and min(score) > res.fun - 1.0e-8:
            terms = list(zip(l[rows[pos]], d))
            proof, lo = b.certify(data, terms, y)
            if abs(lo - res.fun) > 1.0e-7:
                raise ArithmeticError("Dual check failed")
            ids.update(cols[use])
            select.update(l[rows[pos]])
            return dict(
                iterations=it + 1, estimate=res.fun, lower=lo, proof=proof, dual=terms
            )
        if min(margin) < -1.0e-8:
            rows = np.union1d(rows, np.argsort(margin)[:24])
        if min(score) <= res.fun - 1.0e-8:
            cols = np.union1d(cols, np.argsort(score)[:16])
    raise ArithmeticError("No price certificate")


def study(k, n):
    r.verify("shared")
    path = ROOT / f"ring-{k}{n}.json"
    m = r.rec.read(path)
    if (
        m["data"] != sha(path.with_suffix(".npy"))
        or m["code"] != sha(b.ring.__file__)
        or m["algebra"] != sha(b.ring.a.__file__)
    ):
        raise ValueError("Changed ring model")
    c = np.load(path.with_suffix(".npy"), mmap_mode="r")
    ends = line(c, m["guard"])
    source = ROOT / "bound-H4.json"
    saved = r.rec.read(source)
    t = r.rec.read(g.ROOT / "isolate.json")
    arch = g.cb.tx.Archive()
    data, l, a, q, meta = g.setup("full", arch)
    if meta["files"] != t["files"]:
        raise ValueError("Updated constraints")
    ids = set(arch.index) | {
        i for trial in [*t["tests"].values(), t["ratio"]] for i, w in trial["trial"]
    }
    select = {name for row in saved["tests"].values() for name, v in row["dual"]}
    tests = {}
    out = dict(
        code=sha(__file__),
        source=sha(path),
        original=sha(source),
        protocol=sha(ROOT / "shared.sha256"),
        tests=tests,
    )
    for scope in ("others", "absent"):
        valid = b.keep(l, scope)
        labels, x, s = l[valid], a[valid], q[valid]
        result = tests[scope] = {"count": len(labels) // 2}
        for tag, y in (
            ("point", ends[:, 0]),
            ("slope", ends[:, 1]),
            ("each", ends.min(axis=1)),
            ("free", down(c.min(axis=1) - m["guard"])),
        ):
            if k == "H" and n == 4 and tag in ("free", "point"):
                test = saved["tests"][scope + "-" + tag]
                proof, lo = b.certify(data, test["dual"], objective(y))
                if proof != test["proof"]:
                    raise ArithmeticError("Different bound")
                result[tag] = test
            else:
                result[tag] = search(data, labels, x, s, ids, select, objective(y))
            print(k, n, scope, tag, result[tag]["lower"], flush=True)
        for tag in ("slope", "each"):
            start, end = (Fraction(result[z]["lower"]) for z in ("point", tag))
            cut = (
                0
                if start <= 0
                else (1 if end > 0 else down(float(start / (start - end))))
            )
            result["max_" + tag] = cut
        save(ROOT / f"shared-{k}{n}.json", jsonable(out))
        del x


if __name__ == "__main__":
    for key in sys.argv[1:]:
        study(key[0], int(key[1:]))
