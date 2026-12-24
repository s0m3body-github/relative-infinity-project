"""Smallest third-shell scale compatible with all 54.4 eV priority rows."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter()
import sys
import json
from pathlib import Path
import numpy as np
from . import interval_audit as h
from .data import save, sha
from .g_return import jsonable


def study(root, names):
    # Include the parent third-shell observations only. Higher target models
    # have a different projector and do not inherit the parent readout.
    mat, labels, arrays = [], [], {}
    rows = h.td.readings()
    lo = np.array([2 * r["lower"] - r["observed"] for r in rows])
    hi = np.array([2 * r["upper"] - r["observed"] for r in rows])
    for name in names:
        y = np.load(root / (name + ".npz"))
        arrays[name] = y
        axis, pairs = h.panel(name, y["counts"])
        labels.extend(axis)
        mat.extend(np.column_stack((pairs, np.zeros(len(pairs)))))
        if "-" not in name:
            for i, v in enumerate(y["third"].T):
                labels.extend([name + f"/n3/{i}:lower", name + f"/n3/{i}:upper"])
                mat.extend([np.r_[v, -lo[i]], np.r_[-v, hi[i]]])
    a = np.array(mat)
    n = a.shape[1] - 1
    solution = h.linprog(
        np.r_[np.zeros(n), 1.0],
        A_ub=-a,
        b_ub=np.zeros(len(mat)),
        A_eq=[np.r_[np.ones(n), 0.0]],
        b_eq=[1.0],
        method="highs",
    )
    if not solution.success:
        # Homogenize. Divide weights and the common scale by their
        # positive sum 1+s. Strict separation then covers unbounded s.
        matrix = a / np.max(abs(a), axis=1)[:, None]
        proof = h.certificate(labels, matrix)
        if proof["verified_upper"] >= 0:
            raise ArithmeticError("Unverified infeasibility")
        return dict(feasible=False, message=solution.message, dual=proof)
    w, scale = solution.x[:-1], solution.x[-1]
    result = {}
    for name, y in arrays.items():
        r = h.read(np.tensordot(w, y["counts"], axes=1))
        if (
            max(abs(r["signed"][j]) for j in h.km.ALL if j != 105) > 1 + 1e-6
            or not r["absolute"]["inside"]
        ):
            raise ArithmeticError("Priority check failed")
        if "-" not in name:
            v = w @ y["third"]
            if min(v - scale * lo) < -1e-7 or max(v - scale * hi) > 1e-7:
                raise ArithmeticError("Third shell failed")
            r["third"] = v
        result[name] = r
    # Reject every scale up to a slightly smaller value. The matrix is
    # affine in scale, so its endpoint columns span all intermediate cases.
    bound = float(scale - 1e-5)
    matrix = np.hstack([a[:, :-1], a[:, :-1] + bound * a[:, [-1]]])
    matrix /= np.max(abs(matrix), axis=1)[:, None]
    proof = h.certificate(labels, matrix)
    if proof["verified_upper"] >= 0:
        raise ArithmeticError("Unverified threshold")
    return dict(
        feasible=True,
        scale=scale,
        excluded_through=bound,
        dual=proof,
        weights=w,
        diagnostic=result,
        tight=[labels[i] for i, v in enumerate(a @ solution.x) if abs(v) < 1e-9],
    )


if __name__ == "__main__":
    root = Path(sys.argv[1])
    names = ["34", "36", "34-p1", "36-p1", "34-p2", "36-p2"]
    data = dict(inputs={k: sha(root / (k + ".npz")) for k in names})
    for key, ids in [
        ("34", ["34"]),
        ("36", ["36"]),
        ("parents", names[:2]),
        ("all", names),
    ]:
        t = study(root, ids)
        data[key] = t
        print(
            key,
            t.get("scale"),
            [k for k in t.get("tight", []) if "n3" in k],
            t.get("message"),
        )
    save(root / "threshold.json", jsonable(data))
