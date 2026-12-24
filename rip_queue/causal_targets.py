"""Simultaneous absolute-band sensitivity and orbital discrepancy at fixed weights."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import numpy as np
from . import causal_calibration as c
from .data import save, sha
from .g_return import jsonable

cb, pb, ROOT = c.cb, c.pb, c.ROOT


def difference(x, y):
    # Round down for a lower bound on 36 minus 34.
    return np.nextafter(x - y, -np.inf)


def study():
    archive = cb.tx.Archive()
    data, labels, a, b, _, names, docs = cb.assemble(archive)
    prior = ROOT / "calibration.json"
    d = cb.off.snap.read(prior)["tests"]
    report = dict(
        code=sha(__file__), docs=docs, prior=sha(prior), shared={}, differences={}
    )
    abs_rows = np.array([c.absolute(k) for k in labels])
    q = np.char.find(labels, "/105:") >= 0
    is_fold = np.isin([k.split("/")[0] for k in labels], cb.tj.FOLDS)
    all_events = np.ones(a.shape[1], bool)
    ids = sorted({i for t in d.values() for i, w in t["trial"]})
    for n, opt in [(1718, "james"), (950, "williams"), (950, "james")]:
        mask = (np.arange(len(labels)) < 2 * n) & (~abs_rows | q)
        cb.pref.replace(labels, a, data, opt)
        t = cb.game(a[mask], b[mask], ids, all_events)
        if "trial" not in t:
            raise ArithmeticError("No direct solution")
        choices, w = zip(*t["trial"])
        assert min(w) >= 0 and abs(sum(w) - 1) < 1.0e-10 and 0.75 <= t["level"] <= 1.25
        rows = np.flatnonzero(mask)
        margins = a[np.ix_(rows, choices)] @ w + t["level"] * b[mask]
        if min(margins) <= 0:
            raise ArithmeticError("Infeasible transfer")
        results = {}
        for k in [*cb.p.NAMES, *cb.tj.FOLDS, *(names if n == 1718 else [])]:
            x, y = np.array(w) @ data[k][0][list(choices), 105]
            results[k] = x / y
        lo, hi = cb.pref.edges(opt)
        assert lo < min(results.values()) <= max(results.values()) < hi
        t.update(predictions=results, kept=int(len(rows) // 2))
        report["shared"][f"{n}/{opt}"] = t
        print(
            n,
            opt,
            min(results.values()),
            max(results.values()),
            t["level"],
            t["margin"],
            flush=True,
        )
        save(ROOT / "targets.json", jsonable(report))
    for n, tag, targets in [
        (1718, "original", ["", "-p1", "-p2"]),
        (1718, "relative", ["-p2"]),
        (950, "original", ["-p2"]),
        (694, "original", ["-p2"]),
    ]:
        mask = np.arange(len(labels)) < 2 * max(n, 950)
        if n == 694:
            mask &= ~is_fold
        mask &= ~(abs_rows if tag == "relative" else q)
        assert mask.sum() == 2 * d[f"{n}/{tag}/1"]["kept"]
        use = a[mask]
        for suffix in targets:
            x, y = [data[parent + suffix][0][:, 105] for parent in ("36", "34")]
            assert np.all(x[:, 1] == 1) and np.all(y[:, 1] == 1)
            obj = np.column_stack([difference(x[:, 0], y[:, 0]), x[:, 1]])
            t = pb.optimum(labels[mask], use, b[mask], obj, -1, ids)
            t["lower"] = pb.ceiling(data, t["dual"], obj, -1)
            if abs(t["lower"] - t["estimate"]) > 1.0e-7:
                raise ArithmeticError("Discrepant minimum")
            ids = sorted(set(ids) | {i for i, w in t["trial"]})
            key = f"{n}/{tag}/36{suffix}-34{suffix}"
            report["differences"][key] = t
            print(key, t["lower"], t["estimate"], flush=True)
            save(ROOT / "targets.json", jsonable(report))
        del use


if __name__ == "__main__":
    study()
