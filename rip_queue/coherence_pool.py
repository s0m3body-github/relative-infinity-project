"""Mix strictly interior encounter scales, then ask for one fit stable across scales."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from . import coherence_interior as ci
from .data import save, sha
from .g_return import jsonable

cs = ci.cs
STRIDE = 8 * cs.STEP


def combine(ids, x, levels):
    if (
        not levels
        or list(levels) != sorted(set(levels))
        or min(levels) < 0
        or max(levels) >= len(ci.RADII) - 1
    ):
        raise ValueError("Require strictly interior ordered samples")
    names = [ids]
    values = [x[levels[0], 0]]
    for j in levels:
        for i in range(2, 8):
            names.append(ids + j * STRIDE + i * cs.STEP)
            values.append(x[j, i])
    return np.concatenate(names), np.concatenate(values)


def unpack(i):
    j, k = divmod(i, STRIDE)
    return ci.RADII[j], k


def study(source, nodes, out):
    info = json.loads((nodes / "interior.json").read_bytes())
    if info["code"] != sha(ci.__file__) or info["radii"] != ci.RADII.tolist():
        raise ValueError("Changed interior")
    keys = ("code", "edge", "score", "dense", "radii", "inputs", "waves")
    sign = ci.s.digest({k: info[k] for k in keys})
    numbers = []
    data = []
    digest = hashlib.sha256()
    for i, laws, _, _ in ci.s.ts.jobs({}, nodes):
        path = nodes / f"{i:03d}.npz"
        digest.update(sha(path).encode())
        x, _ = ci.validate(path, i, laws, source, sign)
        numbers.append(192 * i + laws)
        data.append(x)
    if info["digest"] != digest.hexdigest():
        raise ValueError("Changed data")
    ids = ci.s.lib.ids(np.concatenate(numbers))
    x = np.concatenate(data, axis=3).reshape(len(ci.RADII), 8, len(ids), 974, 2)
    del data
    record = dict(
        code=sha(__file__),
        source=sha(nodes / "interior.json"),
        digest=info["digest"],
        cases={},
    )
    for key, levels in (("wide", [0, 1, 2]), ("interior", [0, 1, 2, 3])):
        names, y = combine(ids, x, levels)
        cases = record["cases"][key] = {}
        for panel, extra in (("expanded", True), ("original", False)):
            tests = cases[panel] = {}
            for stage in ("both", "all", "ten", "nominal"):
                c, pick = ci.select(stage, extra)
                start = cs.pr.seed(c) + [
                    j for j, t in enumerate(c) if t[0] in (16.5, 30)
                ]
                t = tests[stage] = cs.pr.price(y[:, pick], c, names, start)
                if "weights" in t:
                    all_c, ix = ci.select("both", True)
                    t["transfer"] = ci.tp.errors(
                        cs.r.project(y, names, t["weights"])[ix], all_c
                    )
                print(
                    key,
                    panel,
                    stage,
                    t.get("maximum"),
                    len(t.get("weights", [])),
                    flush=True,
                )
                save(out, jsonable(record))
                if "weights" in t:
                    break
        del y
    names = np.concatenate([ids + i * cs.STEP for i in cs.complement([1])])
    for levels in ([1, 2], [2, 3], [0, 1, 2, 3]):
        key = "stable-" + "-".join(map(str, levels))
        tests = record["cases"][key] = {}
        for stage in ("nominal", "ten", "all", "both"):
            cols, pick = ci.select(stage, True)
            c = [(f"{j}-{e}", n, i, row) for j in levels for e, n, i, row in cols]
            a = np.concatenate(
                [x[j, cs.complement([1])].reshape(-1, 974, 2)[:, pick] for j in levels],
                axis=1,
            )
            start = [
                h * len(cols) + i
                for h in range(len(levels))
                for i in cs.pr.seed(cols)
                + [u for u, v in enumerate(cols) if v[0] in (16.5, 30)]
            ]
            t = tests[stage] = cs.pr.price(a, c, names, start)
            print(key, stage, t.get("maximum"), len(t.get("weights", [])), flush=True)
            save(out, jsonable(record))
            if "maximum" in t:
                break


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("source", "nodes", "out"):
        p.add_argument(k, type=Path)
    study(**vars(p.parse_args()))
