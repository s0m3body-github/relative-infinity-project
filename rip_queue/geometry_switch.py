"""Use an intrinsic encounter property to select the fixed or split boundary."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)
import argparse
import json
from pathlib import Path
import numpy as np
from . import geometry_share as gs
from .data import save, sha
from .g_return import jsonable

ga = gs.ga
pr = gs.pr


def features(index):
    i, j = divmod(index, 192)
    s = ga.gp.rp.SHAPES[i]
    _, local, arc, negative, mode, spin = ga.gp.rp.LAWS[j]
    return {
        "pair": bool(s.neighbor),
        "opposite-sign": s.neighbor < 0,
        "same-sign": s.neighbor > 0,
        "outer": s.radius > 4.5,
        "gap": s.neighbor != 0 and ga.gp.R[s.i + 1] - ga.gp.R[s.i] > 1,
        "two-positions": s.branch >= 2,
        "opposed": s.branch == 3,
        "aligned": s.branch == 2,
        "ground": s.angle == 0,
        "dipole": s.angle == 1,
        "mixed": s.angle in (2, 3),
        "transverse": s.angle == 4,
        "local": bool(local),
        "arc": bool(arc),
        "negative": bool(negative),
        "isolated": mode == 0,
        "uniform": mode == 1,
        "directional": mode == 2,
        "shared": spin == 0,
        "singlet": spin == 1,
        "triplet": spin == 2,
    }


def study(folder, extra, nodes, source, controls, price, panel, out):
    info, ids, x = ga.read(folder, extra, nodes, source, controls, price)
    old = json.loads(panel.read_bytes())
    if (
        old["digest"] != info["digest"]
        or old["control_digest"] != info["control_digest"]
    ):
        raise ValueError("Stale sweep")
    mask = gs.pair.pick(ids, [])
    base = ids[mask]
    p = np.searchsorted(ids, base + gs.OFFSET)
    np.testing.assert_array_equal(ids[p], base + gs.OFFSET)
    a, b = x[mask], x[p]
    del x
    cols = ga.columns()
    use = pr.seed(cols)
    info.update(switch=sha(__file__), panel=sha(panel), size=len(base))
    flags = [features(k) for k in base]
    for key in flags[0]:
        for reverse in (False, True):
            take = np.array([v[key] != reverse for v in flags])
            labels = base + gs.OFFSET * take
            order = np.argsort(labels)
            y = np.where(take[:, None, None], b, a)
            t = pr.price(y[order], cols, labels[order], use)
            if "weights" in t:
                t.update(
                    all_signed=t["full_signed"],
                    all_prediction=t["full_prediction"],
                    all_passes=len(cols),
                )
            name = ("except-" if reverse else "") + key + "-all"
            info["cases"][name] = t
            print(name, len(t.get("weights", [])), t.get("maximum"), flush=True)
        save(out, jsonable(info))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in (
        "folder",
        "extra",
        "nodes",
        "source",
        "controls",
        "price",
        "panel",
        "out",
    ):
        p.add_argument(k, type=Path)
    study(**vars(p.parse_args()))
