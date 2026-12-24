"""Find a small set of extra one-sided angular constraints for the integral limit."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import causal_bounds as cb, packet_bound as pb
from .data import save, sha
from .g_return import jsonable

ROOT = cb.ROOT


def study():
    arch = cb.tx.Archive()
    data, labels, a, b, ranges, names, docs = cb.assemble(arch)
    optimum = cb.off.snap.read(ROOT / "integral.json")["tests"]["full/0.0/1334"]
    # The smaller and larger problems share a feasible starting support.
    ids = np.unique([i for i, w in optimum["trial"]] + arch.index)
    nominal = np.flatnonzero(
        (np.arange(len(labels)) < 1900) & (np.char.find(labels, "/105:") < 0)
    )
    scale = np.maximum(np.max(abs(a), axis=1), abs(b))
    q = data["34-p2"][0][:, 105]
    if not np.all(q[:, 1] == 1.0):
        raise ValueError("Non-unit denominator")
    out = dict(
        code=sha(__file__), source=sha(ROOT / "integral.json"), docs=docs, tests={}
    )
    extra = [
        (int(np.flatnonzero(labels == label)[0]), w)
        for label, w in optimum["dual"]
        if "54.3943/" in label
    ]

    def ceiling(items):
        nonlocal ids
        rows = np.r_[nominal, np.array(items, dtype=int)]
        for step in range(120):
            n = len(ids)
            s = scale[rows]
            y = cb.tj.scan.h.linprog(
                np.r_[-q[ids, 0], 0.0],
                A_ub=-np.c_[a[np.ix_(rows, ids)], b[rows]] / s[:, None],
                b_ub=np.zeros(len(rows)),
                A_eq=[np.r_[np.ones(n), 0.0]],
                b_eq=[1.0],
                bounds=[(0, None)] * n + [(0.75, 1.25)],
                method="highs",
                options={
                    "primal_feasibility_tolerance": 1.0e-10,
                    "dual_feasibility_tolerance": 1.0e-10,
                },
            )
            if not y.success:
                raise ArithmeticError(y.message)
            w = -y.ineqlin.marginals / s
            h = w > 0
            c = w @ b[rows]
            price = q[:, 0] + w[h] @ a[rows[h]] + max(0.75 * c, 1.25 * c)
            if price.max() + y.fun < 1.0e-8:
                break
            ids = np.union1d(ids, np.argsort(price)[-16:])
        else:
            raise ArithmeticError("Price failed")
        dual = list(zip(labels[rows[h]], w[h], strict=True))
        bound = pb.ceiling(data, dual, q, 1)
        if abs(bound + y.fun) > 1.0e-7:
            raise ArithmeticError("Inconclusive price")
        take = y.x[:-1] > 0
        mix = list(zip(ids[take], y.x[:-1][take], strict=True))
        margins = a[:, ids[take]] @ y.x[:-1][take] + b * y.x[-1]
        if (margins[rows] / scale[rows]).min() < -1.0e-8:
            raise ArithmeticError("Infeasible")
        key = ",".join(labels[items]) if items else "baseline"
        out["tests"][key] = dict(
            bound=bound, estimate=-y.fun, scale=y.x[-1], dual=dual, trial=mix
        )
        print(key, bound, flush=True)
        save(ROOT / "angles.json", jsonable(out))
        return bound, margins

    chosen = []
    value, margins = ceiling(chosen)
    while value >= 2.55:
        candidate = max(
            ((j, w) for j, w in extra if j not in chosen),
            key=lambda t: -margins[t[0]] * t[1],
        )[0]
        if margins[candidate] >= 0:
            raise ArithmeticError("Expected an adverse margin")
        chosen.append(candidate)
        value, margins = ceiling(chosen)
    for k in chosen.copy():
        trial = [j for j in chosen if j != k]
        if len(trial) and ceiling(trial)[0] < 2.55:
            chosen = trial
    out["sufficient"] = list(labels[chosen])
    save(ROOT / "angles.json", jsonable(out))


if __name__ == "__main__":
    study()
