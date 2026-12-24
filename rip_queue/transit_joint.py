"""Find the first incompatible observations or stability assumptions for each law."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import transit_low as lo
from .data import save, sha
from .g_return import jsonable

r = lo.r
sc = r.sc
tp = lo.tp


def selection(mode, energy):
    cols = tp.columns() + lo.columns(16.5) + lo.columns(30)
    pick = sc.indices(cols[:826], mode)
    off = {"16.5": range(826, 886), "30": range(886, 910), "both": range(826, 910)}[
        energy
    ]
    pick = list(pick) + list(off)
    return [cols[i] for i in pick], pick


def study(folder, extra, source, beam, nodes, low, out):
    info, ids, x = sc.load(folder, extra, source, beam, nodes)
    prior = json.loads(low.read_bytes())
    if info["digest"] != prior["digest"] or sha(lo.__file__) != prior["code"]:
        raise ValueError("Stale sweep")
    info.update(
        code=sha(__file__),
        low=sha(low),
        cases={},
        columns=[v[:3] for v in selection("both", "both")[0]],
    )
    blocks = [x[[r.ts.RULES.index(k) for k in lo.p.KEYS]]]
    for e in (16.5, 30):
        z, err = lo.data(folder, extra, source, e)
        rows = tp.gp.ds.rows()[str(e)]
        blocks.append(
            z[:, :, :, [i for i, t in enumerate(rows) if t["priority"]]].reshape(
                len(lo.p.KEYS), len(ids), -1, 2
            )
        )
    data = np.concatenate(blocks, axis=2)
    for i, key in enumerate((*lo.p.KEYS, "pooled")):
        report = info["cases"][key] = {}
        if key == "pooled":
            mat = data.reshape(-1, 910, 2)
            names = np.concatenate([ids + j * 13 * tp.STRIDE for j in range(len(data))])
        else:
            mat = data[i]
            names = ids
        for energy in ("16.5", "30", "both"):
            if key != "pooled" and energy == "30":
                continue
            tests = report[energy] = {}
            for mode in sc.MODES:
                cols, pick = selection(mode, energy)
                start = sc.pr.seed(cols) + [
                    h for h, c in enumerate(cols) if c[0] in (16.5, 30)
                ]
                t = sc.pr.price(mat[:, pick], cols, names, start)
                tests[mode] = t
                if "weights" not in t:
                    break
                y = r.project(mat, names, t["weights"])
                signed = tp.errors(y, selection("both", "both")[0])
                t["every_signed"] = signed
                np.testing.assert_allclose(
                    signed[pick], t["full_signed"], rtol=0.0, atol=2e-8
                )
            print(
                key,
                energy,
                mode,
                t.get("maximum"),
                len(t.get("weights", [])),
                flush=True,
            )
            if (
                mode == "nominal"
                and "maximum" in t
                and energy == "16.5"
                and key != "pooled"
            ):
                break
        save(out, jsonable(info))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "source", "beam", "nodes", "low", "out"):
        p.add_argument(k, type=Path)
    study(**vars(p.parse_args()))
