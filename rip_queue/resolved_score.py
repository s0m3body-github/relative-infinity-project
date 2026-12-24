"""Hydrogen transfer, count mixtures and the earlier forward-light limits."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from pathlib import Path
import hashlib
import json
import numpy as np
from . import resolved_beam as rb
from . import kinetic_contrast as kc
from .data import save, sha
from .g_return import jsonable

fold = rb.fold
km = kc.km
rp = rb.rp
ds = rp.ds
BOTH = (34, 36)
LIMITS = Path("repo/continuity/hydrogen-kinetic-contrast.json")
ANG = (0.0, *rb.WIDTHS)
BACK = [41, 42, 43, 68]
CORE = [15, 8, 66, 54, 87]


def upper(a, ids, n, edges):
    p, q = a[:, int(n == 36), 96].T
    cols = []
    for target, j, kind in edges:
        if kind not in ("lower", "upper") or target not in BOTH:
            raise ValueError("Invalid edge")
        x, y = a[:, int(target == 36), j].T
        cols.append((x - km.ROWS[j][kind] * y) * (1 if kind == "lower" else -1))
    v = np.column_stack(cols)
    # First check whether the other readings are compatible at all.
    test = km.dm.solve(v / np.maximum(np.mean(abs(v), axis=0), 1e-14))
    if "separator" in test:
        z = test["separator"] / np.maximum(np.mean(abs(v), axis=0), 1e-14)
        return dict(
            edges=edges, target=n, infeasible=True, multipliers=z, maximum=max(v @ z)
        )
    bound = kc.bound(p, q, v)
    bound["nearest"] = ids[bound["nearest"]]
    bound["weights"] = [(ids[i], w) for i, w in bound["weights"]]
    return dict(edges=edges, target=n, **bound)


def load(nodes, beam, extra):
    fp = rp.stamp(ds.sw.LOCAL, extra)
    bp = rb.stamp(ds.sw.LOCAL, extra)
    digest = hashlib.sha256()
    values = []
    defect = 0.0
    for i in range(len(rp.SHAPES)):
        name = f"{i:03d}.npz"
        with np.load(nodes / name, allow_pickle=False) as rec, np.load(
            beam / name, allow_pickle=False
        ) as v:
            if (
                int(rec["index"]) != i
                or json.loads(str(rec["inputs"])) != fp
                or json.loads(str(v["inputs"])) != bp
                or str(v["fit"]) != sha(nodes / name)
            ):
                raise ValueError(f"Stale files for {i}")
            rate = rec["rate"]
            t = v["ids"]
            np.testing.assert_array_equal(t[rate[t] != 0], np.flatnonzero(rate > 0))
            a = np.broadcast_to(
                rec["angular"][:, None], (len(rate), len(ANG), 2, 106, 2)
            ).copy()
            a[t, 1:] = v["angular"]
            if i == 0:
                baseline = a[t[rate[t] == 0].item()].copy()
            if np.any(rate == 0):
                if not np.allclose(a[rate == 0, 0], baseline[0], atol=2e-10, rtol=0.0):
                    raise ValueError("Bare counts changed")
                a[rate == 0] = baseline
            values.append((rate, rec["rms"], a, rec["other"]))
            defect = max(defect, float(rec["defect"]), float(v["defect"]))
        for p in (nodes / name, beam / name):
            digest.update(sha(p).encode())
    data = [np.concatenate(v) for v in zip(*values, strict=True)]
    if (
        not all(np.isfinite(v).all() for v in data)
        or min(data[0]) < 0
        or np.min(data[2][..., 1]) <= 0
    ):
        raise ArithmeticError("Invalid detector data")
    return (
        dict(
            digest=digest.hexdigest(),
            inputs=bp,
            defect=defect,
            limits=sha(LIMITS),
            code=sha(__file__),
            solver=sha(km.dm.__file__),
            bound=sha(kc.__file__),
        ),
        *data,
    )


def summarize(rate, rms, a, ctrl):
    y = a[..., 0] / a[..., 1]
    err = abs(ds.et.signed(km.ROWS, y))
    passes = (err[..., km.ALL] <= 1).sum(axis=-1)
    worst = err[..., km.ALL].max(axis=(1, 2, 3))
    gate = km.ks.gate(y)
    q = 0
    kept = []
    for n, e in km.OLD:
        k = ds.et.search.SIZES[e]
        rows = ds.rows()[str(e)][:k]
        mask = [i for i, r in enumerate(rows) if e == 100 or r["priority"]]
        kept.append((abs(ds.et.signed(rows, ctrl[:, q : q + k]))[:, mask]) <= 1)
        q += k
    assert q == ctrl.shape[1]
    controls = np.column_stack([v.all(axis=1) for v in kept]).reshape(len(rate), 2, 3)
    ok = controls[:, :, :2].all(axis=(1, 2))
    hits = (err <= 1).all(axis=2)
    f = hits[:, :, 96]
    b = hits[:, :, 68]
    back = hits[:, :, BACK].all(axis=-1)
    r = hits[:, :, 15]
    scores = passes.min(axis=(1, 2))
    best = passes[:, 0].min(axis=1)

    def group(sel):
        ids = np.flatnonzero(sel)
        j = ids[ok[ids] & r[ids].all(axis=1)]
        out = dict(
            count=len(ids),
            zero=sum(rate[ids] == 0),
            fit=ids[rms[ids].argmin()],
            rms=min(rms[ids]),
            control=sum(ok[ids]),
            forward=ids[f[ids, 0]],
            backward=sum(b[ids, 0]),
            joint=ids[f[ids, 0] & b[ids, 0]],
            yields=sum(back[ids, 0]),
            stable_yields=sum(back[ids].all(axis=1)),
            stable_forward=sum(f[ids].all(axis=1)),
            maximin_h20=y[ids, 0, :, 96].min(axis=1).max(),
            best=max(best[ids]),
            gate=gate[ids, 0].max(axis=0),
            joint_gate=gate[ids, 0].min(axis=1).max(),
            full=sum(best[ids] == 64),
        )
        if len(j):
            winner = j[np.lexsort((worst[j], -scores[j]))[0]]
            out.update(
                winner=winner,
                score=passes[winner],
                max_error=worst[winner],
                retained=len(j),
                best_nominal=max(best[j]),
            )
        return out

    law = np.arange(len(rate)) % len(rp.IDS)
    result = {}
    for s, sel in (("resolved", rp.RESOLVED[law]), ("common", ~rp.RESOLVED[law])):
        result[s] = group(sel)
        for k, name in enumerate(rp.NAMES):
            result[s + "-" + name] = group(sel & (rp.MODE[law] == k))
    return result


def decide(a, ids, ctrl, rows, widths=(0,), control=False, targets=BOTH):
    data = []
    labels = []
    for k in widths:
        for n in targets:
            for j in rows:
                t = a[:, k, int(n == 36)]
                if j == "contrast":
                    data.append(km.contrast(t[:, [96, 99]]))
                    row = km.BAND
                else:
                    data.append(t[:, j])
                    row = km.ROWS[j]
                labels.append((ANG[k], n, j, row))
    if control:
        start = 0
        allrows = ds.rows()
        for n, e in km.OLD:
            for j, row in enumerate(allrows[str(e)][: ds.et.search.SIZES[e]]):
                if e in (100, 50):
                    x = ctrl[:, start]
                    data.append(np.column_stack((x, np.ones_like(x))))
                    labels.append((e, n, j, row))
                start += 1
    return km.decide(np.stack(data, axis=1), labels, ids)


def study(nodes, beam, extra, out):
    info, rate, rms, angular, other = load(nodes, beam, extra)
    info["search"] = summarize(rate, rms, angular, other)
    print(
        info["defect"], info["search"]["resolved"], info["search"]["common"], flush=True
    )
    save(out, jsonable(info))
    prior = json.loads(LIMITS.read_bytes())["bounds"]
    bound = info["bounds"] = {}
    mixes = info["mixtures"] = {}
    zero = int(np.flatnonzero(rate == 0)[0])
    info["zero"] = zero
    for name, pick in [
        ("resolved", rp.RESOLVED),
        ("common", ~rp.RESOLVED),
        ("all", np.ones(len(rp.IDS), bool)),
    ]:
        ids = np.union1d(
            zero, np.flatnonzero((rate > 0) & np.tile(pick, len(rp.SHAPES)))
        )
        a = angular[ids]
        ctrl = other[ids]
        for key in ("inner-34", "inner-36", "normalized-and-populations"):
            case = prior[key]
            z = upper(a[:, 0], ids, case["target"], case["edges"])
            bound[name + "-" + key] = z
            print(name, key, z.get("upper"), z.get("maximum"), flush=True)

        def test(key, *args, **kw):
            case = decide(a, ids, ctrl, *args, **kw)
            mixes[name + "-" + key] = case
            print(
                name, key, len(case.get("weights", [])), case.get("maximum"), flush=True
            )
            save(out, jsonable(info))
            return "weights" in case

        test("forward", [96])
        test("core", [96, 68, *CORE])
        test("back", BACK)
        test("both", [96, *BACK, *CORE])
        test("middle", km.MID)
        test("full", km.ALL)
        if name == "common":
            continue
        test("stable-back", [*BACK, 15], range(4), True)
        test("stable-core", [96, 68, *CORE], range(4), True)
        test("stable-both", [96, *BACK, *CORE], range(4), True)
        test("stable-with-Q", [96, 68, 15, 8, 66, 105], range(4), True)
        test("stable-17", [*rp.kp.db.ROWS, "contrast", 96, 68], range(3), True)
        test("both-controls", [96, *BACK, *CORE], control=True)
        test(
            "shape",
            [j for j in km.MID if km.ROWS[j]["channel"] != "p_over_Q"] + ["contrast"],
        )
        for n in BOTH:
            test(f"middle-{n}", km.MID, targets=(n,))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("nodes", "beam", "extra", "out"):
        parser.add_argument(name, type=Path)
    study(**vars(parser.parse_args()))
