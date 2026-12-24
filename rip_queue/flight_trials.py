"""Price the 70 degree constraint with fixed strengths and nonnegative event weights."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from . import flight_scores as fs
from .data import save, sha
from .g_return import jsonable

km = fs.km
ds = fs.ds
fm = fs.fm
rp = fs.rp


def panel(a, c, p, rows, widths, energies=(100, 50, 54), small=False, spin=True):
    cols = [(w, n, i, km.ROWS[i]) for w in fs.W[:widths] for n in fs.BOTH for i in rows]
    angular = a[:, :widths, :, :, :][:, :, :, rows, :].reshape(len(a), -1, 2)
    vals = [angular]
    use = [i for i, t in enumerate(fs.labels()) if t[0] in energies and fs.control(t)]
    if use:
        cols.extend(fs.labels()[i] for i in use)
        z = c[:, use]
        vals.append(np.stack((z, np.ones_like(z)), axis=-1))
    if spin:
        use = [i for i, t in enumerate(fs.spin_labels()) if small or t[1] != 12]
        cols.extend(fs.spin_labels()[i] for i in use)
        vals.append(fs.table(p)[:, use])
    return np.concatenate(vals, axis=1), cols


def decide(x, labels, ids):
    """Price all columns. Add several extreme rows to the small LP in each round."""
    rows = [t[3] for t in labels]
    v = km.dm.margins(x, rows)
    norm = np.mean(abs(v), axis=0)
    if np.min(norm) <= 0 or not np.isfinite(v).all():
        raise ValueError("Degenerate constraints")
    a = np.ascontiguousarray((v / norm).T)
    del v
    active = [0]
    result = dict(labels=[t[:3] for t in labels])
    for step in range(500):
        u = a[:, active]
        sol = linprog(
            np.r_[np.zeros(len(active)), -1.0],
            A_ub=np.column_stack((-u, np.ones(len(u)))),
            b_ub=np.zeros(len(u)),
            A_eq=np.array([[1.0] * len(active) + [0.0]]),
            b_eq=[1.0],
            bounds=[(0, None)] * len(active) + [(None, None)],
            method="highs",
            options={
                "primal_feasibility_tolerance": 1e-9,
                "dual_feasibility_tolerance": 1e-9,
            },
        )
        if not sol.success:
            raise ArithmeticError(sol.message)
        w = np.maximum(sol.x[:-1], 0.0)
        w /= w.sum()
        low = min(u @ w)
        if low > 1e-8:
            y = np.einsum("i,ijk->jk", w, x[active])
            pred = y[:, 0] / y[:, 1]
            err = ds.et.signed(rows, pred)
            if np.max(abs(err)) > 1.0:
                raise ArithmeticError("Invalid mixture")
            return dict(
                **result,
                weights=[(ids[k], z) for k, z in zip(active, w, strict=True) if z > 0],
                signed=err,
                prediction=pred,
                minimum=low
            )
        z = np.maximum(-sol.ineqlin.marginals, 0.0)
        z /= z.sum()
        pos = np.flatnonzero(z)
        out = sum(z[i] * a[i] for i in pos)
        if max(out) < -1e-8:
            edges = [
                (*labels[i // 2][:3], ("lower", "upper")[i % 2], z[i] / norm[i])
                for i in pos
            ]
            # Re-evaluate the certificate directly on the original counts.
            bound = np.zeros(len(ids))
            for i, edge in zip(pos, edges, strict=True):
                key = edge[-2]
                n, d = x[:, i // 2].T
                bound += edge[-1] * (n - rows[i // 2][key] * d) * (1 - 2 * (i % 2))
            if not max(bound) < -1e-8:
                raise ArithmeticError("Invalid exclusion")
            return dict(
                **result, edges=edges, maximum=max(bound), nearest=ids[bound.argmax()]
            )
        out[active] = -np.inf
        pick = np.argpartition(out, -min(3, len(out)))[-3:]
        pick = [int(k) for k in pick if np.isfinite(out[k])]
        if not pick:
            break
        active.extend(sorted(pick, key=lambda k: -out[k]))
    raise ArithmeticError("Unresolved mixture")


def study(nodes, source, extra, out):
    info, ids, a, c, p = fs.load(nodes, source, extra)
    info.update(
        size=len(ids),
        frozen=fs.replay(ids, a, c, p),
        singles=fs.singles(ids, a, c, p),
        trials=sha(__file__),
        cases={},
    )
    save(out, jsonable(info))
    print("verified", len(ids), info["defect"], flush=True)
    split = rp.RESOLVED[ids % len(rp.IDS)] | (ids == 0)
    rows = fs.HIGHLIGHTS

    def test(name, families, selected, indices, widths, **options):
        blocks = []
        keys = []
        for j in families:
            ix = np.flatnonzero(selected[j] if selected.ndim == 2 else selected)
            if not len(ix):
                continue
            block, labels = panel(
                a[j, ix], c[j, ix], p[j, ix], indices, widths, **options
            )
            blocks.append(block)
            keys.append(ids[ix] + fs.STRIDE * j)
        x = blocks[0] if len(blocks) == 1 else np.concatenate(blocks)
        del blocks, block
        t = decide(x, labels, np.concatenate(keys))
        if "weights" in t:
            fam, loc = np.divmod([i for i, w in t["weights"]], fs.STRIDE)
            ix = np.searchsorted(ids, loc)
            np.testing.assert_array_equal(ids[ix], loc)
            weights = np.array([w for i, w in t["weights"]])
            z = [np.einsum("i,i...->...", weights, v[fam, ix]) for v in (a, c, p)]
            t["details"] = fs.report(*z)
            t["fractions"] = np.bincount(fam, weights, minlength=len(fm.FAMILIES))
        info["cases"][name] = t
        print(name, len(t.get("weights", [])), t.get("maximum"), flush=True)
        save(out, jsonable(info))
        return "weights" in t

    N = len(fm.FAMILIES)
    for j, key in enumerate(fm.FAMILIES):
        test(key + "-50", [j], split, rows, 4)
        test(key + "-100", [j], split, rows, 5)
        test(key + "-head", [j], split, fs.HEAD, 4)
        test(key + "-center", [j], split, km.ALL, 1, energies=(100, 50))
    # Choose the lifetime or spread from the original training counts only.
    err = ds.et.signed(fs.ROWS["100"][:25], c[:, :, :25])
    picked = np.mean(err**2, axis=-1).argmin(axis=0)
    info["training"] = np.bincount(picked[split], minlength=N)
    group = (np.arange(N)[:, None] == picked) & split
    for name, families, sel in [
        ("training", range(N), group),
        ("times", range(1, 5), split),
        ("lengths", range(5, 8), split),
        ("finite", range(1, N), split),
        ("plus", range(N), split),
        ("all", range(N), ids >= 0),
    ]:
        test(name + "-50", families, sel, rows, 4)
        ok = test(name + "-100", families, sel, rows, 5)
        if ok:
            test(name + "-small", families, sel, rows, 5, small=True)
        test(name + "-full", families, sel, km.ALL, 1)
        if name in ("finite", "all"):
            test(name + "-head", families, sel, fs.HEAD, 5)
            test(name + "-angles", families, sel, rows, 5, energies=(), spin=False)
            test(name + "-medium", families, sel, rows, 3)
            test(name + "-width", families, sel, km.ALL, 2, energies=(), spin=False)
            test(name + "-center", families, sel, km.ALL, 1, energies=(100, 50))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("nodes", "source", "extra", "out"):
        parser.add_argument(k, type=Path)
    study(**vars(parser.parse_args()))
