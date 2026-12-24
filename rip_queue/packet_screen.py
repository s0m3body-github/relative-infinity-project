"""Price new signed packets against the frozen obstruction, then solve the joint test."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from fractions import Fraction
import json
from pathlib import Path
import numpy as np
from .packet_study import h, p, ROOT, NLAW, save, sha, jsonable
from . import verify_scale
from . import packet_study as study

OLD = Path("build/interval-audit/results")
NAMES = ("34", "36", "34-p1", "36-p1", "34-p2", "36-p2")


def bands(name, y, third):
    for i in h.km.ALL:
        row = h.km.ROWS[i]
        lo, hi = h.adjudication.interval() if i == 105 else (row["lower"], row["upper"])
        yield f"{name}/{i}", y[:, i, 0], y[:, i, 1], lo, hi
    if "-" not in name:
        for i, row in enumerate(h.td.readings()):
            yield f"{name}/n3/{i}", third[:, i], None, 2 * row["lower"] - row[
                "observed"
            ], 2 * row["upper"] - row["observed"]


def read_panel(folder, add_old=True):
    info = json.loads((folder / "manifest.json").read_bytes())
    if info["code"] != sha(study.__file__):
        raise ValueError("Survey code changed")
    spec = None
    data = {}
    for name in NAMES:
        f = folder / (name + ".npz")
        if sha(f) != info["reports"][name]:
            raise ValueError(f)
        with np.load(f) as a:
            if spec is not None:
                np.testing.assert_array_equal(spec, a["spec"])
            spec = a["spec"]
            y, third = a["counts"], a["third"]
        if add_old:
            with np.load(OLD / (name + ".npz")) as b:
                y = np.concatenate((b["counts"], y))
                if "-" not in name:
                    third = np.concatenate((b["third"], third))
        data[name] = (y, third)
    return spec, data


def build(data):
    labels = []
    matrix = []
    scale = []
    for name, (y, third) in data.items():
        for label, n, d, lo, hi in bands(name, y, third):
            if d is not None and np.min(d) <= 0:
                raise ArithmeticError("Invalid denominator")
            labels.extend((label + ":lower", label + ":upper"))
            if d is None:
                matrix.extend((n, -n))
                scale.extend((-lo, hi))
            else:
                matrix.extend((n - lo * d, hi * d - n))
                scale.extend((0.0, 0.0))
    return labels, np.array(matrix), np.array(scale)


def score_priors(labels, a, b):
    frozen = verify_scale.verify(OLD)
    dual = dict((label, float(Fraction(w))) for label, w in frozen["dual"])
    z = np.array([dual.get(label, 0.0) for label in labels])
    value = z @ a
    np.testing.assert_allclose(
        value[:159], frozen["column_sums"][:-1], atol=2e-14, rtol=0.0
    )
    np.testing.assert_allclose(z @ b, frozen["scale_coefficient"], atol=2e-14, rtol=0.0)
    return value


def game(labels, a, rounds=150):
    """Double oracle with all rows and columns repriced after every optimization."""
    scale = np.max(abs(a), axis=1)
    if np.min(scale) <= 0 or not np.isfinite(a).all():
        raise ValueError("Unscaled margin")
    x = a / scale[:, None]
    ids = np.unique(np.r_[0, np.argmax(x, axis=1)[::13]])
    active = np.unique(np.r_[np.argmin(x.mean(axis=1)), np.argmin(x[:, ids], axis=0)])
    for step in range(rounds):
        v = x[np.ix_(active, ids)]
        m, n = v.shape
        sol = h.linprog(
            np.r_[np.zeros(n), -1.0],
            A_ub=np.c_[-v, np.ones(m)],
            b_ub=np.zeros(m),
            A_eq=[np.r_[np.ones(n), 0.0]],
            b_eq=[1.0],
            bounds=[(0, None)] * n + [(None, None)],
            method="highs",
            options={
                "primal_feasibility_tolerance": 1e-9,
                "dual_feasibility_tolerance": 1e-9,
            },
        )
        if not sol.success:
            raise ArithmeticError(sol.message)
        w = sol.x[:-1]
        q = -sol.ineqlin.marginals
        keep = w > 0
        use = q > 0
        low = x[:, ids[keep]] @ w[keep]
        high = q[use] @ x[active[use]]
        if high.max() < -1e-9 or low.min() > 1e-9 or high.max() - low.min() < 2.0e-8:
            break
        extra = np.argsort(high)[-12:]
        ids = np.union1d(ids, extra)
        active = np.union1d(active, np.argsort(low)[:16])
    else:
        raise ArithmeticError("No verified conclusion")
    result = dict(
        iterations=step + 1,
        lower=low.min(),
        upper=high.max(),
        trial=[(int(i), t) for i, t in zip(ids, w) if t > 0],
        dual=[(labels[i], q0 / scale[i]) for i, q0 in zip(active, q) if q0 > 0],
    )
    if result["upper"] < 0:
        # A conservative upper bound for evaluation of the positive dual
        # on the stored floating point margins, allowing rounding in each product.
        coeff = q[use] / scale[active[use]]
        terms = a[active[use]]
        absolute = abs(coeff) @ abs(terms)
        result["verified_upper"] = max(
            coeff @ terms + 10 * len(coeff) * np.finfo(float).eps * absolute
        )
        if result["verified_upper"] >= 0:
            raise ArithmeticError("Unverified exclusion")
    return result


def screen(folder):
    spec, data = read_panel(folder)
    labels, a, b = build(data)
    scores = score_priors(labels, a, b)[159:]
    good = np.ones(len(spec), bool)
    stats = {}
    for name, (y, third) in data.items():
        y = y[159:]
        val = y[:, :, 0] / y[:, :, 1]
        passed = abs(p.ds.et.signed(h.km.ROWS, val)) <= 1
        lo, hi = h.adjudication.interval()
        passed[:, 105] = (val[:, 105] >= lo) & (val[:, 105] <= hi)
        hit = passed[:, 96] & passed[:, 68]
        good &= hit
        stats[name] = dict(
            maximum=val[:, [0, 13, 96, 105]].max(axis=0),
            missed_by_all=[i for i in h.km.ALL if not passed[:, i].any()],
            max_passes=passed[:, h.km.ALL].sum(axis=1).max(),
            both=hit.sum(),
        )
    summary = dict(
        input=sha(folder / "manifest.json"),
        count=len(spec),
        both_all=good.sum(),
        panels=stats,
        prior_positive=np.flatnonzero(scores > 0),
        maximum=max(scores),
        best=spec[scores.argmax()],
        tests={},
    )
    print(
        "positive",
        len(summary["prior_positive"]),
        summary["maximum"],
        summary["best"],
        flush=True,
    )
    mask = np.array(["/n3/" not in k for k in labels])
    for key, mat, rows in [
        ("new-priority", a[mask, 159:], np.array(labels)[mask]),
        ("union-nominal", a + b[:, None], labels),
        ("union-free", np.column_stack((a, b)), labels),
    ]:
        res = game(rows, mat)
        print(
            key,
            res["lower"],
            res["upper"],
            len(res["dual"]),
            len(res["trial"]),
            flush=True,
        )
        summary["tests"][key] = res
        save(folder / "screen.json", jsonable(summary))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=ROOT / "nominal")
    screen(**vars(parser.parse_args()))
