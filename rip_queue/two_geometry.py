"""Measure the necessary distortion of the path probabilities in the relaxed fit."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import json
from fractions import Fraction
import numpy as np
from . import two_joint as tj, packet_bound as pb, packet_exact as pe
from .data import save, sha
from .g_return import jsonable


def opposite(old):
    ix = {tuple(v): i for i, v in enumerate(old)}
    if len(ix) != len(old):
        raise ValueError("Repeated path")
    try:
        return np.array([ix[(*v[:-1], -v[-1])] for v in old])
    except KeyError as e:
        raise ValueError("Missing opposite path") from e


def mirrors(old, delta, direction=0):
    if not 0 <= delta <= 1 or direction not in (-1, 0, 1):
        raise ValueError("Invalid bias")
    rev = opposite(old)
    groups = []
    for i, j in enumerate(rev):
        if j < i:
            continue
        if j == i:
            v = np.zeros(len(old))
            v[i] = 1.0
            groups.append(v)
        else:
            for d in [direction] if direction or not delta else [-1, 1]:
                v = np.zeros(len(old))
                v[i] = (1 + np.sign(old[i][-1]) * d * delta) / 2
                v[j] = 1.0 - v[i]
                groups.append(v)
    return np.stack(groups, axis=1)


def asymmetry(old, w):
    x = np.array(w)
    return np.sum(abs(x - x[opposite(old)])) / 2


def make_table(old, n):
    # A balanced pair carries zero cost. Its excess in either direction costs one.
    pair = mirrors(old, 0.0)
    singles = np.flatnonzero([t[-1] != 0 for t in old])
    g = np.column_stack((pair, np.eye(len(old))[:, singles]))
    cost = np.zeros(n - len(old) + g.shape[1])
    cost[pair.shape[1] : g.shape[1]] = 1.0
    return g, cost


def price(labels, a, b, cost, seed):
    """Price all signed paths and add violated detector rows at each solve."""
    scale = np.maximum(np.max(abs(a), axis=1), abs(b))
    ids = np.unique(seed)
    active = np.unique(np.argsort((a[:, ids].mean(axis=1) + b) / scale)[:100])
    for step in range(120):
        sub = a[np.ix_(active, ids)]
        m = len(ids)
        r = tj.scan.h.linprog(
            np.r_[cost[ids], 0.0],
            A_ub=-np.c_[sub, b[active]] / scale[active, None],
            b_ub=np.zeros(len(active)),
            A_eq=[np.r_[np.ones(m), 0.0]],
            b_eq=[1.0],
            bounds=[(0, None)] * m + [(0.75, 1.25)],
            method="highs-ipm",
            options={
                "primal_feasibility_tolerance": 1e-10,
                "dual_feasibility_tolerance": 1e-10,
                "ipm_optimality_tolerance": 1.0e-11,
                "maxiter": 250,
            },
        )
        if not r.success:
            raise ArithmeticError(r.message)
        w = r.x[:-1]
        s = r.x[-1]
        used = w > 0
        margin = (a[:, ids[used]] @ w[used] + s * b) / scale
        q = -r.ineqlin.marginals / scale[active]
        coef = q @ b[active]
        use = q > 0
        reduced = q[use] @ a[active[use]] + max(0.75 * coef, 1.25 * coef) - cost
        gap = reduced.max() + r.fun
        if not step % 5:
            print(
                "mass solve", step, m, len(active), r.fun, margin.min(), gap, flush=True
            )
        if margin.min() >= -1.0e-9 and gap < 1.0e-9:
            break
        ids = np.union1d(ids, np.argsort(reduced)[-20:])
        active = np.union1d(active, np.argsort(margin)[:24])
    else:
        raise ArithmeticError("No verified price")
    return dict(
        estimate=r.fun,
        scale=s,
        trial=list(zip(ids[used], w[used], strict=True)),
        dual=list(zip(np.array(labels)[active[use]], q[use], strict=True)),
    )


def min_mass(data, labels, a, b, old, seed, outer):
    g, cost = make_table(old, a.shape[1])
    # Seed with every old path and just the previously feasible non-legacy support.
    shift = g.shape[1] - len(old)
    seed = [*range(g.shape[1]), *[i + shift for i, w in seed if i >= len(old)]]
    x = tj.grouped(a, g)
    t = price(labels, x, b, cost, seed)
    t["expanded"] = tj.joint.lift(t["trial"], g)
    w = np.zeros(len(old))
    for i, p in t["expanded"]:
        if i < len(w):
            w[i] = p
    if abs(asymmetry(old, w) - t["estimate"]) > 1.0e-8:
        raise ArithmeticError("Unpaired mass mismatch")
    # The auxiliary columns are exact singletons and half-pairs. The scale may
    # move anywhere in its box. Certify the numerator for the signed objective.
    bound, c = pb.cert.margins(data, t["dual"], True)
    bound = np.r_[
        pb.cert.up(
            bound[: len(old)] @ g
            + 4 * np.finfo(float).eps * (abs(bound[: len(old)]) @ g)
        ),
        bound[len(old) :],
    ]
    offset = pb.cert.up(float(c * (Fraction(5, 4) if c >= 0 else Fraction(3, 4))))
    t["lower"] = -max(pb.cert.up(pb.cert.up(bound + offset) - cost))
    if abs(t["estimate"] - t["lower"]) > 1e-8:
        raise ArithmeticError("Loose bound")
    return t


def study(root=tj.ROOT):
    data, _ = tj.inputs(root)
    old, g = tj.joint.original()
    proof = json.loads((root / "joint.json").read_bytes())["tests"]
    out = dict(code=sha(__file__), joint=sha(root / "joint.json"), tests={})

    def add(name, t):
        out["tests"][name] = t
        print(
            name,
            t.get("lower"),
            t.get("estimate"),
            t.get("upper"),
            t.get("minimum", {}).get("estimate"),
            flush=True,
        )
        save(root / "geometry.json", jsonable(out))

    for tag, outer in [("primary", None), ("outer", tj.pf.envelopes())]:
        data = {k: v[:2] for k, v in data.items()}
        labels, a, b = tj.system(data, outer)
        omit = np.char.find(labels, "/105:") >= 0
        spaces = np.array([v.split("/")[0] for v in labels])
        full = ~omit & ~np.isin(spaces, tj.FOLDS)
        seed = proof["independent" if outer is None else "outer-independent"][
            "example"
        ]["mix"]
        add(
            "mass-" + tag,
            min_mass(data, labels[full], a[full], b[full], old, seed, outer),
        )
        if outer is not None:
            break
        for key, mask, groups in [
            ("symmetric", full, mirrors(old, 0.0)),
            ("width10", full | (~omit & np.isin(spaces, tj.FOLDS[:2])), None),
            ("both", ~omit, None),
        ]:
            r = tj.pl.solve(labels[mask], a[mask], b[mask], data, groups)
            t = r.get("minimum", r)
            r["exact"] = pe.verify(
                {k: v[:2] for k, v in data.items()}, t["dual"], groups=groups
            )
            add(key, r)
        del a


if __name__ == "__main__":
    study()
