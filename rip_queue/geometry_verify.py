"""Reconstruct every fitted control and separately score all omitted controls."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import geometry_all as ga
from . import geometry_transfer as gt
from .data import save, sha
from .g_return import jsonable


def subset(names, t, tag):
    active = ga.use(ga.columns(), tag)
    signed = np.array(t["all_signed"])
    np.testing.assert_allclose(signed[active], t["full_signed"], rtol=0.0, atol=2e-8)
    return dict(
        weights=t["weights"],
        signed=[signed[names.index(k)] for k in ga.gp.labels()],
        active=active,
        full_signed=signed,
    )


def study(source, extra, panel, out):
    info = json.loads(panel.read_bytes())
    if info["code"] != sha(ga.__file__):
        raise ValueError("Stale control fit")
    names = [tuple(k) for k in info["columns"]]
    if names != [t[:3] for t in ga.columns()]:
        raise ValueError("Changed measurements")
    fits = {
        k: subset(names, t, k.rsplit("-", 1)[1])
        for k, t in info["cases"].items()
        if "weights" in t
    }
    if not fits:
        raise ValueError("No fit to replay")
    gt.study(source, extra, panel, out, selected=fits)
    report = json.loads(out.read_bytes())
    report["verification"] = sha(__file__)
    for key, v in report["results"].items():
        print(
            key,
            len(fits[key]["active"]),
            v["full_change"],
            v["report"]["priority"],
            v["report"]["controls"],
            v["report"]["spin_passes"],
            flush=True,
        )
    save(out, jsonable(report))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("source", "extra", "panel", "out"):
        p.add_argument(k, type=Path)
    study(**vars(p.parse_args()))
