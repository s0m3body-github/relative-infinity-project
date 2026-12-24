"""Can any random choice of trained encounters recover the measured angular pattern?"""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from . import kinetic_score as ks
from . import dual_mixture as dm
from .data import save, sha
from .g_return import jsonable

kp = ks.kp
ds = kp.ds
ROWS = ds.rows()["54.4"]
BAND = dict(
    lower=ROWS[96]["lower"] / ROWS[99]["upper"],
    upper=ROWS[96]["upper"] / ROWS[99]["lower"],
    observed=ROWS[96]["observed"] / ROWS[99]["observed"],
    priority=True,
)
MID = [
    i for i, r in enumerate(ROWS) if r["priority"] and 20 <= (r["angle"] or 0) <= 120
]
ALL = [i for i, r in enumerate(ROWS) if r["priority"]]
OLD = [(n, e) for n in (34, 36) for e in (100, 50, 54)]


def contrast(counts):
    if not np.allclose(counts[:, 0, 1], counts[:, 1, 1], rtol=0.0, atol=1e-12):
        raise ValueError("Mismatched 2p normalization")
    return counts[:, :, 0]


def decide(data, labels, ids):
    result = dm.search(data, labels, ids, list(range(len(labels))))
    result.pop("passes", None)
    result["labels"] = [r[:3] for r in labels]
    return result


def load(nodes, counts, extra):
    hashes = kp.stamp(ds.sw.LOCAL, extra)
    inputs = ks.stamp(extra)
    verify = hashlib.sha256()
    trained = []
    rates = []
    rms = []
    defects = []
    bounds = {n: [] for n in (34, 36)}
    for i in range(len(ds.dl.PAIRS)):
        for mode in ("fit", "bounds"):
            path = nodes / f"{mode}-{i:03d}.npz"
            with np.load(path, allow_pickle=False) as rec:
                if int(rec["index"]) != i or json.loads(str(rec["inputs"])) != hashes:
                    raise ValueError(f"Inconsistent inputs {path}")
                if mode == "fit":
                    trained.append(rec["trained"])
                    rates.append(rec["rate"])
                    rms.append(rec["rms"])
                    defects.append(float(rec["defect"]))
                else:
                    for n, t in zip(
                        (34, 36), json.loads(str(rec["limits"])), strict=True
                    ):
                        bounds[n].append(t)
            verify.update(sha(path).encode())
    rate = np.concatenate(rates)
    rms = np.concatenate(rms)
    data = np.concatenate(trained, axis=1)
    if (
        not np.isfinite(data).all()
        or not np.isfinite(rate).all()
        or not np.isfinite(rms).all()
    ):
        raise ValueError("Nonfinite trial")
    ids = np.sort(np.r_[np.flatnonzero(rate != 0), np.flatnonzero(rate == 0)[0]])
    a = np.empty((len(ids), len(ks.WIDTHS), 2, 106, 2))
    ctrl = np.empty((len(ids), sum(ds.et.search.SIZES[e] for n, e in OLD)))
    offset = 0
    for i in range(len(ds.dl.PAIRS)):
        with np.load(counts / f"{i:03d}.npz", allow_pickle=False) as rec:
            if (
                str(rec["fit"]) != sha(nodes / f"fit-{i:03d}.npz")
                or json.loads(str(rec["inputs"])) != inputs
            ):
                raise ValueError("Detector output does not match fit")
            ix = rec["ids"]
            if len(ix):
                use = slice(offset, offset + len(ix))
                np.testing.assert_array_equal(ix, ids[use])
                a[use] = rec["angular"]
                ctrl[use] = rec["other"]
                offset += len(ix)
    if (
        offset != len(ids)
        or not np.isfinite(a).all()
        or np.min(a[..., 1]) <= 0
        or not np.isfinite(ctrl).all()
    ):
        raise ArithmeticError("Incomplete detector")
    info = dict(
        inputs=inputs,
        code=sha(__file__),
        solver=sha(dm.__file__),
        digest=verify.hexdigest(),
        size=len(ids),
        defect=max(defects),
        bounds={},
    )
    for n, v in bounds.items():
        info["bounds"][str(n)] = dict(
            cells=sum(t["cells"] for t in v),
            remaining=sum(t["remaining"] for t in v),
            gap=min(t["gap"] for t in v),
            depth=max(t["depth"] for t in v),
            cuts=np.sum([t["cuts"] for t in v], axis=0),
        )
    return info, ids, a, ctrl, rate, rms, data


def summary(data, rms, rate):
    def group(ids):
        out = dict(
            total=len(ids),
            zero=sum(rate[ids] == 0),
            fit=ids[rms[ids].argmin()],
            rms=min(rms[ids]),
        )
        for j, key in enumerate(kp.dt.MODES):
            t = data[j, ids]
            f, r = t[:, :, 0], t[:, :, 1]
            joint = kp.dt.hits(t).all(axis=1)
            ok = ((t[:, :, 14] == 25) & (t[:, :, 15] == 28)).all(axis=1)
            score = t[:, :, 9].min(axis=1)
            out[key] = dict(
                forward=sum(((f >= 0.413) & (f <= 0.429)).all(axis=1)),
                backward=sum(((r >= 1.92) & (r <= 2.42)).all(axis=1)),
                joint=ids[joint],
                joint_ctrl=ids[joint & ok],
                controlled=sum(ok),
                best=max(score),
                retained=max(score[ok]),
                winner=ids[ok][score[ok].argmax()],
                best_gate=max(t[:, :, 12].min(axis=1)),
                max_forward=max(f.min(axis=1)),
                min_worst=min(t[:, :, 10].max(axis=1)),
            )
        return out

    return {
        k: group(np.flatnonzero(np.tile(mask, len(ds.dl.PAIRS))))
        for k, mask in [
            ("independent", ds.MIX == 0),
            ("coupled", ds.MIX != 0),
            *[
                (name, (kp.KIND == i) & (ds.MIX != 0))
                for i, name in enumerate(kp.NAMES)
            ],
        ]
    }


def family(ids, first, zero):
    return (kp.KIND[ids % len(ds.IDS)] >= first) | (ids == zero)


def robust(ids, a, data, zero):
    results = {}
    for name, mask in [
        ("all", ids >= 0),
        ("split", family(ids, 2, zero)),
        ("projected", family(ids, 6, zero)),
    ]:
        pick = mask & ((data[0, ids, :, 14] == 25) & (data[0, ids, :, 15] == 28)).all(
            axis=1
        )
        results[name] = {"size": sum(pick)}
        pop = a[pick]
        v = pop[..., 0] / pop[..., 1]
        errors = abs(ds.et.signed(ROWS, v))
        passes = np.sum(errors[..., ALL] <= 1, axis=-1)
        control = (errors[..., 15] <= 1).all(axis=(1, 2))
        joint = kp.dt.hits(v[..., ds.HOT]).all(axis=(1, 2))
        low = passes.min(axis=(1, 2))
        loss = errors[..., ALL].max(axis=(1, 2, 3))
        middle = ks.gate(v)
        best = np.lexsort((loss, -low, ~control))[0]
        results[name].update(
            winner=ids[pick][best],
            score=passes[best],
            max_gate=middle.max(axis=0),
            joint=sum(joint),
            retained=sum(control),
            best_unrestricted=max(low),
            min_worst=min(loss),
            worst_winner=ids[pick][loss.argmin()],
        )
    return results


def challenge(a, ids, ctrl, path, info):
    cases = info["mixtures"] = {}

    def test(name, targets, rows, widths=(0,), selected=None, use_control=False):
        if selected is None:
            selected = np.ones(len(ids), bool)
        data = []
        labels = []
        for w in widths:
            for n in targets:
                x = a[:, w, int(n == 36)]
                for k in rows:
                    if k == "contrast":
                        v = contrast(x[:, [96, 99]])
                        r = BAND
                    else:
                        v = x[:, k]
                        r = ROWS[k]
                    data.append(v[selected])
                    labels.append((ks.WIDTHS[w], n, k, r))
        if use_control:
            k = 0
            allrows = ds.rows()
            for n, e in OLD:
                for j, r in enumerate(allrows[str(e)][: ds.et.search.SIZES[e]]):
                    if e in (100, 50):
                        v = ctrl[selected, k]
                        data.append(np.column_stack((v, np.ones_like(v))))
                        labels.append((e, n, j, r))
                    k += 1
        table = np.stack(data, axis=1)
        del data
        result = decide(table, labels, ids[selected])
        cases[name] = result
        print(name, len(result.get("weights", [])), result.get("maximum"), flush=True)
        save(path, jsonable(info))
        return "weights" in result

    both = (34, 36)
    split = family(ids, 2, info["zero"])
    projected = family(ids, 6, info["zero"])
    quick = [*kp.db.ROWS, "contrast"]
    test("projected-forward", both, [96], selected=projected)
    for name, sel in (("split", split), ("all", None)):
        test(name + "-headline", both, [96, 68, 15], (0, 1, 2), sel, True)
        test(name + "-hundred", both, [96, 68, 15, 8, 66], (0, 1, 2), sel, True)
        test(name + "-combined", both, [*quick, 96, 68], (0, 1, 2), sel, True)
        test(name + "-middle", both, quick, selected=sel)
        test(name + "-stable", both, quick, (0, 1, 2), sel, True)
    test("nominal-combined", both, [*quick, 96, 68])
    test("nominal-hundred", both, [96, 68, 15, 8, 66])
    test("stable-with-Q", both, [96, 68, 15, 8, 66, 105], (0, 1, 2), None, True)
    test("projected-hundred", both, [96, 68, 15, 8, 66], (0, 1, 2), projected, True)
    test(
        "shape-only",
        both,
        [k for k in MID if ROWS[k]["channel"] != "p_over_Q"] + ["contrast"],
    )
    for n in both:
        test(f"middle-{n}", (n,), quick)
        test(f"inner-{n}", (n,), MID)
    if test("inner", both, MID):
        test("inner-stable", both, MID, (0, 1, 2), use_control=True)
    test("full", both, ALL)


def study(nodes, counts, extra, path):
    info, ids, a, ctrl, rate, rms, data = load(nodes, counts, extra)
    print(info["bounds"], flush=True)
    info["search"] = summary(data, rms, rate)
    info["zero"] = int(ids[rate[ids] == 0].item())
    info["robust"] = robust(ids, a, data, info["zero"])
    save(path, jsonable(info))
    challenge(a, ids, ctrl, path, info)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("nodes", "counts", "extra", "path"):
        p.add_argument(name, type=Path)
    study(**vars(p.parse_args()))
