"""Find the smallest subset of the six return types that covers the nominal panel."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from itertools import combinations
import json
from pathlib import Path
import numpy as np
from . import transit_joint as j
from .data import save, sha
from .g_return import jsonable

r = j.r
lo = j.lo


def groups(size):
    return combinations(range(len(lo.p.KEYS)), size)


def nominal():
    return j.selection("nominal", "both")


def study(folder, extra, source, beam, nodes, joint, out):
    info, ids, x = j.sc.load(folder, extra, source, beam, nodes)
    prior = json.loads(joint.read_bytes())
    if info["digest"] != prior["digest"] or sha(j.__file__) != prior["code"]:
        raise ValueError("Changed inputs")
    cols, pick = nominal()
    info.update(
        code=sha(__file__), joint=sha(joint), cases={}, columns=[v[:3] for v in cols]
    )
    blocks = [x[[r.ts.RULES.index(k) for k in lo.p.KEYS]]]
    for e in (16.5, 30):
        z, err = lo.data(folder, extra, source, e)
        rows = j.tp.gp.ds.rows()[str(e)]
        blocks.append(
            z[:, :, :, [i for i, t in enumerate(rows) if t["priority"]]].reshape(
                len(lo.p.KEYS), len(ids), -1, 2
            )
        )
    data = np.concatenate(blocks, axis=2)
    start = j.sc.pr.seed(cols) + [h for h, c in enumerate(cols) if c[0] in (16.5, 30)]
    for size in range(2, 7):
        found = 0
        for subset in groups(size):
            components = [lo.p.KEYS[i] for i in subset]
            label = "+".join(components)
            matrix = data[list(subset)].reshape(-1, 910, 2)
            names = np.concatenate([ids + i * 13 * j.tp.STRIDE for i in subset])
            v = j.sc.pr.price(matrix[:, pick], cols, names, start)
            info["cases"][label] = v
            if "weights" in v:
                y = r.project(matrix, names, v["weights"])
                signed = j.tp.errors(y, j.selection("both", "both")[0])
                v["every_signed"] = signed
                np.testing.assert_allclose(
                    signed[pick], v["full_signed"], rtol=0.0, atol=2e-8
                )
                found += 1
            print(label, v.get("maximum"), len(v.get("weights", [])), flush=True)
        save(out, jsonable(info))
        if found:
            break


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "source", "beam", "nodes", "joint", "out"):
        p.add_argument(k, type=Path)
    study(**vars(p.parse_args()))
