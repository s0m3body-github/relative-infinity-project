"""Price the forward yield against light and angular constraints on all trained encounters."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from . import kinetic_mixture as km
from .data import save, sha
from .g_return import jsonable


def bound(p, q, margins):
    """For any feasible mixture the ratio of sums cannot exceed max_i (p_i + m_i y)/q_i."""
    if np.min(q) <= 0 or not np.isfinite(margins).all():
        raise ValueError("Invalid data")
    v = p / q
    scale = np.maximum(np.max(abs(margins), axis=0), 1e-12)
    z = margins / scale / q[:, None]
    active = [int(v.argmax())]
    for _ in range(500):
        result = linprog(
            np.r_[np.zeros(z.shape[1]), 1.0],
            A_ub=np.column_stack((z[active], -np.ones(len(active)))),
            b_ub=-v[active],
            bounds=[(0.0, 1e4)] * z.shape[1] + [(None, None)],
            method="highs",
            options={
                "primal_feasibility_tolerance": 1e-10,
                "dual_feasibility_tolerance": 1e-10,
            },
        )
        if not result.success:
            raise ArithmeticError(result.message)
        mult = np.maximum(0.0, result.x[:-1]) / scale
        upper = (p + margins @ mult) / q
        index = int(upper.argmax())
        if upper[index] <= result.fun + 1e-9:
            w = np.maximum(0.0, -result.ineqlin.marginals) / q[active]
            w /= w.sum()
            gap = min(w @ (margins[active] / scale))
            attained = (w @ p[active]) / (w @ q[active])
            if gap < -1e-8 or abs(upper[index] - attained) > 1e-8:
                raise ArithmeticError("Unverified optimum")
            return dict(
                upper=upper[index],
                attained=attained,
                multipliers=mult,
                margin=gap,
                nearest=index,
                weights=[(j, a) for j, a in zip(active, w, strict=True) if a > 0],
            )
        if index in active:
            break
        active.append(index)
    raise ArithmeticError("Did not converge")


def study(nodes, counts, extra, panel, out):
    info, ids, a, ctrl, rate, rms, trained = km.load(nodes, counts, extra)
    report = json.loads(panel.read_bytes())
    if report["digest"] != info["digest"] or report["code"] != info["code"]:
        raise ValueError("Library changed")
    result = dict(panel=sha(panel), code=sha(__file__), bounds={})

    def test(name, n, edges):
        p, q = a[:, 0, int(n == 36), 96].T
        columns = []
        for which, i, kind in edges:
            r = km.ROWS[i]
            x, y = a[:, 0, int(which == 36), i].T
            columns.append((x - r[kind] * y) * (1 if kind == "lower" else -1))
        z = bound(p, q, np.column_stack(columns))
        w = z["weights"]
        z["counts"] = sum(f * a[j, 0] for j, f in w)
        z["weights"] = [(ids[j], f) for j, f in w]
        z["nearest"] = ids[z["nearest"]]
        z["edges"] = edges
        z["target"] = n
        result["bounds"][name] = z
        print(name, z["upper"], len(w), flush=True)
        save(out, jsonable(result))

    mix = report["mixtures"]
    for key in ("inner-34", "inner-36", "normalized-and-populations"):
        case = (
            json.loads(panel.with_name("hydrogen-kinetic-light.json").read_bytes())[
                "mixtures"
            ][key]
            if key == "normalized-and-populations"
            else mix[key]
        )
        target = next(n for w, n, k, s, v in case["edges"] if k == 96)
        rest = [(n, i, s) for w, n, i, s, v in case["edges"] if i != 96]
        test(key, target, rest)
        if key == "normalized-and-populations":
            for j, (n, i, s) in enumerate(rest):
                test(f"drop-{n}-{i}", target, rest[:j] + rest[j + 1 :])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("nodes", "counts", "extra", "panel", "out"):
        p.add_argument(name, type=Path)
    study(**vars(p.parse_args()))
