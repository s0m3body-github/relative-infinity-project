"""Can any random mixture of the individually trained encounters pass both targets?"""

from simulator.job_budget import enter, solver_workers

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from . import dual_audit as da
from .data import save, sha
from .g_return import jsonable

ds = da.ds
ENERGIES = (54.4, 50, 54, 100)


def margins(counts, rows):
    n, d = counts.transpose(2, 0, 1)
    if np.min(d) <= 0:
        raise ValueError("Nonpositive count")
    l, h = np.array([(r["lower"], r["upper"]) for r in rows]).T
    return np.stack((n - l * d, h * d - n), axis=2).reshape(len(n), -1)


def solve(a, limit=400):
    """Either nonnegative normalized weights or a separating combination of edges."""
    active = [0]
    for _ in range(limit):
        v = a[active]
        sol = linprog(
            np.r_[np.zeros(len(v)), -1],
            A_ub=np.column_stack((-v.T, np.ones(a.shape[1]))),
            b_ub=np.zeros(a.shape[1]),
            A_eq=np.array([[1.0] * len(v) + [0]]),
            b_eq=[1.0],
            bounds=[(0, None)] * len(v) + [(None, None)],
            method="highs",
        )
        if not sol.success:
            raise ArithmeticError(sol.message)
        w = np.maximum(sol.x[:-1], 0)
        w /= sum(w)
        low = min(w @ v)
        if low > 1e-8:
            return {
                "weights": [(i, x) for i, x in zip(active, w, strict=True) if x > 0],
                "minimum": low,
            }
        z = np.maximum(-sol.ineqlin.marginals, 0.0)
        z /= sum(z)
        ids = np.flatnonzero(z)
        # Re-evaluate the coefficients on every component, without a solver tolerance.
        y = sum(z[i] * a[:, i] for i in ids)
        if y.max() < -1e-8:
            return {"separator": z, "maximum": max(y)}
        if y.argmax() in active:
            break
        active.append(int(y.argmax()))
    raise ArithmeticError("Unresolved mixture")


def init(extra, nodes):
    global model, directory
    model = da.dt.Survey(ds.sw.LOCAL, extra)
    directory = nodes


def run(i):
    with np.load(directory / f"fit-{i:03d}.npz", allow_pickle=False) as rec:
        rate = rec["rate"]
        expected = rec["trained"][0]
    ids = np.flatnonzero(ds.MIX != 0)
    blocks = []
    for e in ENERGIES:
        for j, n in enumerate((34, 36)):
            t = ds.Profile(model.beams[n, e], ds.dl.PAIRS[i])
            v = t.counts(*t.change(ids, rate[ids]))
            m = da.dt.metrics(model.rows, e, v[:, :, 0] / v[:, :, 1])
            target = (
                expected[ids, j, :14]
                if e == 54.4
                else expected[ids, j, {100: 14, 50: 15, 54: 16}[e]]
            )
            np.testing.assert_allclose(m, target, atol=2e-8, rtol=0.0)
            blocks.append(v)
    return np.concatenate(blocks, axis=1)


def panel(rows):
    return [
        (e, n, j, r)
        for e in ENERGIES
        for n in (34, 36)
        for j, r in enumerate(rows[f"{e:g}"][: ds.et.search.SIZES[e]])
    ]


def search(counts, labels, ids, selected):
    # Scale each count margin by its mean absolute value across the retained components.
    sub = counts[:, selected]
    rows = [labels[k][-1] for k in selected]
    v = margins(sub, rows)
    norm = np.mean(abs(v), axis=0)
    if np.min(norm) <= 0:
        raise ArithmeticError("Degenerate constraints")
    a = np.ascontiguousarray((v / norm).T)
    result = solve(a.T)
    if "separator" in result:
        z = result.pop("separator") / norm
        val = v @ z
        if not max(val) < -1e-8:
            raise ArithmeticError("Unverified separator")
        result["maximum"] = max(val)
        result["nearest"] = int(ids[val.argmax()])
        result["edges"] = [
            (*labels[selected[j // 2]][:3], ("lower", "upper")[j % 2], z[j])
            for j in np.flatnonzero(z)
        ]
    else:
        mix = result["weights"]
        pooled = sum(w * counts[i] for i, w in mix)
        y = pooled[:, 0] / pooled[:, 1]
        errors = ds.et.signed([r[-1] for r in labels], y)
        if max(abs(errors[selected])) > 1:
            raise ArithmeticError("Invalid mixture")
        result.update(
            weights=[(int(ids[i]), w) for i, w in mix],
            prediction=y,
            signed=errors,
            passes={
                f"{n}-{e:g}": int(
                    sum(
                        abs(errors[i]) <= 1
                        for i, (ev, t, _, r) in enumerate(labels)
                        if ev == e and t == n and (r["priority"] or e == 100)
                    )
                )
                for e in ENERGIES
                for n in (34, 36)
            },
        )
    return result


def shape_panel(counts, labels, target):
    """Eliminate an arbitrary positive common divisor of the angular 2p yields."""
    data, rows, light = [], [], []
    for k, (e, n, j, r) in enumerate(labels):
        if e != 54.4 or (target is not None and n != target) or not r["priority"]:
            continue
        if r["angle"] is None or not 20 <= r["angle"] <= 120:
            continue
        if r["channel"] == "p_over_Q":
            light.append((j if target is not None else [n, j], r, counts[:, k, 0]))
        else:
            data.append(counts[:, k])
            rows.append(labels[k])
    # Every interval [P_i/u_i, P_i/l_i] must intersect every other interval.
    for (i, a, p), (j, b, q) in combinations(light, 2):
        if min(a["lower"], b["lower"], p.min(), q.min()) <= 0:
            raise ValueError("Positive 2p yields and limits required")
        rows.append(
            (
                54.4,
                target,
                [i, j],
                {
                    "lower": a["lower"] / b["upper"],
                    "upper": a["upper"] / b["lower"],
                    "observed": a["observed"] / b["observed"],
                    "priority": True,
                },
            )
        )
        data.append(np.column_stack((p, q)))
    return np.stack(data, axis=1), rows


def scale_window(pooled, labels, target):
    a = [
        (pooled[k], r)
        for k, (e, n, j, r) in enumerate(labels)
        if e == 54.4
        and n == target
        and r["priority"]
        and r["channel"] == "p_over_Q"
        and 20 <= r["angle"] <= 120
    ]
    q = a[0][0][1]
    np.testing.assert_allclose([d for (_, d), r in a], q, rtol=1e-12)
    window = np.array(
        [max(p / r["upper"] for (p, d), r in a), min(p / r["lower"] for (p, d), r in a)]
    )
    if window[0] > window[1]:
        raise ArithmeticError("No common divisor")
    return {"integral": q, "divisor": window, "relative": window / q}


def study(nodes, extra, out, workers):
    info, _, rate, _, _ = da.load(nodes, extra)
    ids = np.flatnonzero(np.tile(ds.MIX != 0, len(ds.dl.PAIRS)))
    labels = panel(ds.rows())
    counts = np.empty((len(ids), len(labels), 2))
    size = sum(ds.MIX != 0)
    with ProcessPoolExecutor(
        solver_workers(workers), initializer=init, initargs=(extra, nodes)
    ) as pool:
        for i, v in enumerate(pool.map(run, range(len(ds.dl.PAIRS)))):
            counts[i * size : (i + 1) * size] = v
            if (i + 1) % 100 == 0:
                print(i + 1, flush=True)
    mask = rate[ids] != 0
    mask[np.flatnonzero(~mask)[0]] = True
    ids = ids[mask]
    counts = counts[mask]
    results = {
        "digest": info["shards_sha"],
        "code": sha(__file__),
        "size": len(ids),
        "labels": [q[:3] for q in labels],
        "cases": {},
    }
    for target in (None, 34, 36):
        for name in (
            ("eight", "inner", "angular", "with50", "all")
            if target is None
            else ("inner", "angular")
        ):
            key = name if target is None else f"{name}-{target}"
            selected = []
            for k, (e, n, j, r) in enumerate(labels):
                if target is not None and n != target:
                    continue
                if e == 54.4:
                    if not r["priority"]:
                        continue
                    if name == "eight" and j not in ds.GATE:
                        continue
                    if name == "inner" and not (
                        r["angle"] is not None and 20 <= r["angle"] <= 120
                    ):
                        continue
                elif not (name == "all" or (name == "with50" and e == 50)) or not (
                    e == 100 or r["priority"]
                ):
                    continue
                selected.append(k)
            item = search(counts, labels, ids, selected)
            print(key, item.get("minimum"), item.get("maximum"), flush=True)
            results["cases"][key] = item
            save(out, jsonable(results))
            if name in ("angular", "with50") and "edges" in item:
                break
    panels = {n: shape_panel(counts, labels, n) for n in (34, 36)}
    for key, targets in (
        ("shape-34", (34,)),
        ("shape-36", (36,)),
        ("shape", (34, 36)),
        ("shared-divisor", (34, 36)),
        ("shape-with50", (34, 36)),
    ):
        if key == "shared-divisor":
            data, rows = shape_panel(counts, labels, None)
        else:
            data = np.concatenate([panels[n][0] for n in targets], axis=1)
            rows = [r for n in targets for r in panels[n][1]]
        if key == "shape-with50":
            keep = [
                k for k, (e, n, j, r) in enumerate(labels) if e == 50 and r["priority"]
            ]
            data = np.concatenate((data, counts[:, keep]), axis=1)
            rows.extend(labels[k] for k in keep)
        item = search(data, rows, ids, list(range(len(rows))))
        item["labels"] = [q[:3] for q in rows]
        if "weights" in item:
            pooled = sum(
                w * counts[np.searchsorted(ids, i)] for i, w in item["weights"]
            )
            item["windows"] = {str(n): scale_window(pooled, labels, n) for n in targets}
            item["original_counts"] = pooled
            if key == "shared-divisor":
                a, b = (item["windows"][str(n)]["divisor"] for n in targets)
                if max(a[0], b[0]) > min(a[1], b[1]):
                    raise ArithmeticError("Disjoint scales")
        results["cases"][key] = item
        print(key, item.get("minimum"), item.get("maximum"), flush=True)
        save(out, jsonable(results))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("nodes", type=Path)
    p.add_argument("extra", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("workers", type=int)
    args = p.parse_args()
    study(args.nodes, args.extra, args.out, args.workers)
