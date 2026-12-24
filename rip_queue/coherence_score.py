"""Price fixed physical energy widths against all measurements, then against beam perturbations."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from . import coherence_scan as s
from .data import save, sha
from .g_return import jsonable

tp = s.tp
r = s.lib.r
pr = r.sc.pr
STEP = 13 * tp.STRIDE
MODES = ("nominal", "ten", "all", "both")


def required(mode):
    c = s.cols()
    idx = list(r.sc.indices(c, mode)) + list(range(826, 910))
    return [c[j] for j in idx], idx


def complement(pick):
    return [i for i in range(len(s.names())) if i not in pick]


def load(folder, extra, source, beam, nodes):
    meta = json.loads((nodes / "meta.json").read_bytes())
    if meta != s.stamp(folder, extra, beam, meta["order"]):
        raise ValueError("Stale sources")
    sign = s.digest(meta)
    digest = hashlib.sha256()
    parts = []
    numbers = []
    defect = 0.0
    for i, laws, _, _ in s.ts.jobs({}, nodes):
        file = nodes / f"{i:03d}.npz"
        digest.update(sha(file).encode())
        with np.load(file, allow_pickle=False) as rec:
            if (
                int(rec["index"]) != i
                or str(rec["signature"]) != sign
                or str(rec["fit"]) != sha(source / file.name)
                or not np.array_equal(rec["laws"], laws)
            ):
                raise ValueError("Stale counts")
            data = rec["data"]
            if (
                data.shape != (8, 5, len(laws), 910, 2)
                or not np.isfinite(data).all()
                or np.min(data[..., 1]) <= 0
                or not float(rec["defect"]) < 1e-8
            ):
                raise ArithmeticError("Invalid response")
            parts.append(data)
            defect = max(defect, float(rec["defect"]))
            numbers.append(192 * i + laws)
    ids = s.lib.ids(np.concatenate(numbers))
    x = np.concatenate(parts, axis=2).reshape(8, len(ids), 910, 2)
    if len(ids) != 510 or not np.all(np.diff(ids) > 0):
        raise ValueError("Invalid library")
    np.testing.assert_allclose(x[0], x[1], rtol=2e-8, atol=2e-9)
    return (
        dict(code=sha(__file__), inputs=meta, digest=digest.hexdigest(), defect=defect),
        ids,
        x,
    )


def table(ids, x, group):
    return np.concatenate([ids + i * STEP for i in group]), x[list(group)].reshape(
        -1, 910, 2
    )


def price(ids, x, key):
    c, pick = required(key)
    start = pr.seed(c) + [i for i, v in enumerate(c) if v[0] in (16.5, 30)]
    t = pr.price(x[:, pick], c, ids, start)
    if "weights" in t:
        y = r.project(x, ids, t["weights"])
        z = tp.errors(y, s.cols())
        np.testing.assert_allclose(z[pick], t["full_signed"], rtol=0.0, atol=2e-8)
        t.update(
            every_signed=z,
            every_prediction=y[:, 0] / y[:, 1],
            scores={tag: sum(abs(z[required(tag)[1]]) <= 1) for tag in MODES},
        )
    return t


def replay(ids, x):
    fit = tp.ROOT / "hydrogen-transit-score.json"
    weights = json.loads(fit.read_bytes())["cases"]["coherent"]["both"]
    ref = np.array(weights["full_signed"])
    changed = []
    for y in x:
        z = tp.errors(r.project(y, ids, weights["weights"]), s.cols())
        changed.append(dict(signed=z, passes=sum(abs(z[:826]) <= 1)))
    np.testing.assert_allclose(changed[0]["signed"][:826], ref, atol=2e-7, rtol=0.0)
    return dict(
        reference=sha(fit),
        change=max(abs(changed[0]["signed"][:826] - ref)),
        cases=dict(zip(s.names(), changed, strict=True)),
    )


def study(folder, extra, source, beam, nodes, out, previous):
    info, ids, x = load(folder, extra, source, beam, nodes)
    info.update(
        replay=replay(ids, x), columns=[v[:3] for v in s.cols()], cases={}, transfer={}
    )
    groups = {k: [i] for i, k in enumerate(s.names()) if i != 1}
    groups.update({f"fixed+{s.names()[i]}": [0, i] for i in range(2, 8)})
    groups.update(shared=[0, 2, 4, 6], renewed=[0, 3, 5, 7], pooled=complement([1]))
    for k, g in groups.items():
        new, y = table(ids, x, g)
        tests = info["cases"][k] = {}
        for mode in MODES:
            t = price(new, y, mode)
            tests[mode] = t
            if "maximum" in t:
                break
        print(k, mode, t.get("maximum"), len(t.get("weights", [])), flush=True)
        save(out, jsonable(info))
    for report in previous:
        other = json.loads(report.read_bytes())
        if other["code"] != sha(__file__) or other["columns"] != [
            list(v[:3]) for v in s.cols()
        ]:
            raise ValueError("Changed protocol")
        record = info["transfer"][str(other["inputs"]["order"])] = dict(
            file=sha(report), tests={}
        )
        for key, cases in other["cases"].items():
            new, y = table(ids, x, groups[key])
            for mode, t in cases.items():
                if "weights" not in t:
                    continue
                z = tp.errors(r.project(y, new, t["weights"]), s.cols())
                pick = required(mode)[1]
                record["tests"][key + "-" + mode] = dict(
                    signed=z,
                    passes=sum(abs(z[pick]) <= 1),
                    worst=max(abs(z[pick])),
                    change=max(abs(z[pick] - t["full_signed"])),
                )
    save(out, jsonable(info))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "source", "beam", "nodes", "out"):
        p.add_argument(k, type=Path)
    p.add_argument("previous", nargs="*", type=Path)
    study(**vars(p.parse_args()))
