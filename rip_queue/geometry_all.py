"""Combine independent angular and control sweeps without changing any strength."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from . import geometry_controls as gc
from .data import save, sha
from .g_return import jsonable

pr = gc.pr
gp = gc.gp


def columns():
    return pr.columns() + gc.columns()


def masks(ids):
    resolved = gp.rp.RESOLVED[ids % 192] | (ids % pr.STRIDE == 0)
    natural = ids // pr.STRIDE != 1
    unmatched = np.array([v[4] != 3 for v in gp.rp.LAWS])[ids % 192]
    return {
        "pooled": slice(None),
        "fixed-boundary": natural,
        "separate-natural": resolved & natural,
        "unmatched": resolved & natural & unmatched,
    }


def use(cols, mode):
    if mode not in ("main", "nominal", "ten", "all"):
        raise ValueError(mode)
    omit = {"nominal": (0.01, 0.025), "ten": (0.025,)}.get(mode, ())
    return [
        j
        for j, t in enumerate(cols)
        if t[0] not in omit and (mode != "main" or t[1] != 12)
    ]


def read(folder, extra, nodes, source, controls, price):
    info, ids, x = pr.load(folder, nodes, source, extra)
    report = json.loads(price.read_bytes())
    # A reproduced archive may have different npz headers. Compare actual content
    # by checking every identifier and replaying the old solutions below.
    if report["inputs"] != info["inputs"] or report["code"] != sha(pr.__file__):
        raise ValueError("Different energies or model")
    inputs = gc.stamp(folder, extra)
    blocks = []
    index = []
    digest = hashlib.sha256()
    replay = worst = 0.0
    for i in range(len(gp.rp.SHAPES)):
        path = controls / f"{i:03d}.npz"
        digest.update(sha(path).encode())
        with np.load(path, allow_pickle=False) as rec:
            if (
                int(rec["index"]) != i
                or str(rec["fit"]) != sha(source / path.name)
                or json.loads(str(rec["inputs"])) != inputs
            ):
                raise ValueError("Stale controls")
            laws = rec["ids"]
            if not len(laws):
                continue
            y = rec["counts"]
            if (
                y.shape != (13, len(laws), 164, 2)
                or not np.isfinite(y).all()
                or np.min(y[..., 1]) <= 0
                or not float(rec["defect"]) < 1e-8
            ):
                raise ArithmeticError("Invalid control")
            index.append(i * 192 + laws)
            blocks.append(y)
            replay = max(replay, float(rec["replay"]))
            worst = max(worst, float(rec["defect"]))
    base = np.concatenate(index)
    np.testing.assert_array_equal(
        ids, np.concatenate([base + j * pr.STRIDE for j in range(13)])
    )
    y = np.concatenate(blocks, axis=1).reshape(len(ids), 164, 2)
    del blocks
    cols = columns()
    info.update(
        code=sha(__file__),
        price=sha(price),
        controls=inputs,
        control_digest=digest.hexdigest(),
        control_defect=worst,
        control_replay=replay,
        columns=[v[:3] for v in cols],
        replay={},
        cases={},
    )
    data = np.concatenate((x, y), axis=1)
    for k, t in report["cases"].items():
        if "weights" not in t:
            continue
        ii, w = zip(*t["weights"])
        p = np.searchsorted(ids, ii)
        np.testing.assert_array_equal(ids[p], ii)
        z = np.einsum("i,ijk->jk", w, data[p])
        err = gp.ds.et.signed([r[-1] for r in cols], z[:, 0] / z[:, 1])
        np.testing.assert_allclose(err[:406], t["full_signed"], atol=2e-8, rtol=0.0)
        info["replay"][k] = dict(
            signed=err, passes=sum(abs(err) <= 1), worst=max(abs(err))
        )
    return info, ids, data


def study(folder, extra, nodes, source, controls, price, out):
    info, ids, x = read(folder, extra, nodes, source, controls, price)
    cols = columns()
    masks_all = masks(ids)

    def trial(name, mode):
        mask = masks_all[name]
        take = use(cols, mode)
        chosen = [cols[j] for j in take]
        initial = pr.seed(chosen)
        if mode in ("nominal", "ten"):
            initial.extend(
                j
                for j, t in enumerate(chosen)
                if t[0] == 0.0 and t[2] in gc.fs.HIGHLIGHTS and j not in initial
            )
        v = x if len(take) == len(cols) else x[:, take, :]
        t = pr.price(v[mask], chosen, ids[mask], initial)
        if "weights" in t:
            ii, w = zip(*t["weights"])
            p = np.searchsorted(ids, ii)
            np.testing.assert_array_equal(ids[p], ii)
            y = np.einsum("i,ijk->jk", w, x[p])
            signed = gp.ds.et.signed([r[-1] for r in cols], y[:, 0] / y[:, 1])
            t.update(
                all_signed=signed,
                all_prediction=y[:, 0] / y[:, 1],
                all_passes=sum(abs(signed) <= 1),
            )
        key = name + "-" + mode
        info["cases"][key] = t
        print(
            key,
            t["size"],
            t.get("maximum"),
            len(t.get("weights", [])),
            t.get("all_passes"),
            flush=True,
        )
        save(out, jsonable(info))
        return "weights" in t

    for name in ("unmatched", "separate-natural", "fixed-boundary", "pooled"):
        if trial(name, "all"):
            break
    else:
        trial("pooled", "main")
        trial("pooled", "ten")
    if "maximum" in info["cases"]["unmatched-all"]:
        trial("unmatched", "ten")
        trial("unmatched", "nominal")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "nodes", "source", "controls", "price", "out"):
        parser.add_argument(k, type=Path)
    study(**vars(parser.parse_args()))
