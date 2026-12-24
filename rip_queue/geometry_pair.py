"""Refit fixed distances plus one geometric mechanism on the same 570 conditions."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import geometry_all as ga
from .data import save, sha
from .g_return import jsonable


def pick(ids, families):
    return ga.masks(ids)["unmatched"] & np.isin(ids // ga.pr.STRIDE, [0, *families])


def groups():
    return {
        **{ga.gp.FAMILIES[j]: [j] for j in range(2, 13)},
        "adjacent": [11, 12],
        "compressed": [2, 3, 4, 5, 6, 7, 12],
        "extent": [8, 9, 10, 11],
    }


def study(folder, extra, nodes, source, controls, price, panel, out):
    info, ids, x = ga.read(folder, extra, nodes, source, controls, price)
    old = json.loads(panel.read_bytes())
    if (
        old["digest"] != info["digest"]
        or old["control_digest"] != info["control_digest"]
    ):
        raise ValueError("Stale sweep")
    info.update(pair=sha(__file__), panel=sha(panel), groups=groups())
    cols = ga.columns()
    use = ga.pr.seed(cols)
    for k, families in groups().items():
        mask = pick(ids, families)
        t = ga.pr.price(x[mask], cols, ids[mask], use)
        if "weights" in t:
            t.update(
                all_signed=t["full_signed"],
                all_prediction=t["full_prediction"],
                all_passes=len(cols),
            )
        info["cases"][k + "-all"] = t
        print(k, len(t.get("weights", [])), t.get("maximum"), flush=True)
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
