"""Sharp bounds for two reserved observable types with the other low energies withheld."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

from fractions import Fraction
import json
import numpy as np
from . import packet_certificate as cert, packet_threshold as pt
from . import packet_controls as controls, packet_screen as scan
from .data import save, sha
from .g_return import jsonable


def optimum(labels, a, b, y, sign, seed):
    """Maximize sign * N/D. Rescale the weights so D is one."""
    n, d = y.T
    if sign not in (-1, 1) or min(d) <= 0 or not np.isfinite(y).all():
        raise ValueError("Invalid detector")
    scaling = np.maximum(abs(b), np.max(abs(a), axis=1))
    ids = np.unique(seed)
    for it in range(120):
        x = a[:, ids] / scaling[:, None]
        mat = np.vstack(
            (
                np.c_[x, b / scaling],
                np.r_[np.full(len(ids), 1.25), -1.0],
                np.r_[np.full(len(ids), -0.75), 1.0],
            )
        )
        res = scan.h.linprog(
            np.r_[-sign * n[ids], 0.0],
            A_ub=-mat,
            b_ub=np.zeros(len(mat)),
            A_eq=[np.r_[d[ids], 0.0]],
            b_eq=[1.0],
            method="highs",
            options={
                "primal_feasibility_tolerance": 1e-9,
                "dual_feasibility_tolerance": 1e-9,
            },
        )
        if not res.success:
            raise ArithmeticError(res.message)
        q = -res.ineqlin.marginals[:-2] / scaling
        coef = q @ b
        price = (sign * n + q @ a + max(coef * 0.75, coef * 1.25)) / d
        if price.max() + res.fun < 1e-8:
            break
        ids = np.union1d(ids, np.argsort(price)[-16:])
    else:
        raise ArithmeticError("Pricing did not converge")
    total = sum(res.x[:-1])
    w = res.x[:-1] / total
    s = res.x[-1] / total
    if (
        min((a[:, ids] @ w + b * s) / scaling) < -1e-8
        or not 0.75 - 1e-9 <= s <= 1.25 + 1e-9
    ):
        raise ArithmeticError("Invalid calibration")
    return dict(
        estimate=-sign * res.fun,
        scale=s,
        trial=[(i, u) for i, u in zip(ids, w) if u > 0],
        dual=[(label, v) for label, v in zip(labels, q) if v > 0],
    )


def ceiling(data, dual, y, sign):
    bound, c = cert.margins(data, dual, True)
    # Summing the margins only increases a feasible signed numerator.
    offset = cert.up(float(c * (Fraction(5, 4) if c >= 0 else Fraction(3, 4))))
    n, d = y.T
    upper = cert.up(cert.up(cert.up(sign * n + bound) + offset) / d)
    return sign * upper.max()


def study(root):
    data = pt.library(root)
    labels, a, b = scan.build(data)
    rows = [
        (k, u, v)
        for k, u, v in controls.extra(root)
        if k.split("/")[0].endswith(("-100", "-50", "-54"))
    ]
    for name in controls.KEYS:
        data[name] = (np.load(root / "controls" / (name + ".npy"), mmap_mode="r"), None)
    labels += [key + s for key, _, _ in rows for s in (":lower", ":upper")]
    a = np.concatenate((a, np.array([col for k, u, v in rows for col in (u, v)])))
    b = np.r_[b, np.zeros(2 * len(rows))]
    ix = np.array(["/105:" not in k for k in labels])
    seed = [
        i
        for i, w in json.loads((root / "limits.json").read_bytes())["tests"]["54"][
            "minimum"
        ]["trial"]
    ]
    report = dict(code=sha(__file__), source=sha(root / "limits.json"), tests={})
    for source, i, sign in [
        ("34-16.5", 6, 1),
        ("36-30", 12, -1),
        ("36-16.5", 6, 1),
        ("34-30", 12, -1),
    ]:
        y = data[source][0][:, i]
        t = optimum(np.array(labels)[ix], a[ix], b[ix], y, sign, seed)
        t["bound"] = ceiling(data, t["dual"], y, sign)
        t["row"] = scan.p.ds.rows()[source.split("-")[1]][i]
        if abs(t["bound"] - t["estimate"]) > 1e-7:
            raise ArithmeticError("Loose certificate")
        report["tests"][source] = t
        print(source, t["estimate"], t["bound"], t["scale"], flush=True)
        save(root / "bound.json", jsonable(report))


if __name__ == "__main__":
    study(scan.ROOT)
