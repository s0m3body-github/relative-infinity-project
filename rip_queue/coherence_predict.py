"""Reconstruct the endpoint weights on completed fresh beams without refitting."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import time
import numpy as np
from . import coherence_dense as d
from .data import save, sha
from .g_return import jsonable

p = d.p


def schedule(n):
    return [(n, "base", e) for e in p.gd.gb.ENERGIES] if n else p.full.cases()


def paths(folder, n, k, e):
    return [
        (
            p.gd.expected(folder, n, e, j)
            if k == "base"
            else p.full.path(folder, n, k, e, j)
        )
        for j in range(113)
    ]


def validate(specs, mix):
    if (
        [i for i, w in mix] != list(range(len(specs)))
        or min(w for _, w in mix) < 0
        or not abs(sum(w for _, w in mix) - 1) < 1e-10
    ):
        raise ValueError("Invalid distribution")


def study(folder, dense, out, n, wait):
    info = json.loads(dense.read_bytes())
    if (
        info["code"] != sha(d.__file__)
        or info["group"] != "pooled"
        or info["mode"] != "both"
        or info["edge"] is None
    ):
        raise ValueError("Wrong detector")
    spec, mix = info["specs"], info["mix"]
    validate(spec, mix)
    out.mkdir(exist_ok=True, parents=True)
    todo = schedule(n)
    deadline = time.monotonic() + wait
    while todo:
        for case in todo.copy():
            i, k, e = case
            files = paths(folder, *case)
            if not all(path.is_file() for path in files):
                continue
            record = dict(
                code=sha(__file__),
                dense=sha(dense),
                predict=sha(p.__file__),
                inputs=[sha(f) for f in files],
                n=i,
                key=k,
                energy=e,
            )
            dest = out / f"{i}-{k}-{e}.json"
            if dest.exists():
                t = json.loads(dest.read_bytes())
                if any(t[a] != v for a, v in record.items()):
                    raise ValueError("Changed inputs")
            else:
                t = d.fresh(folder, *case, spec, mix)
                ref = info["fresh"].get(
                    f"{i}-{e}" if k == "base" else f"{i}-{k}" if e == 54.4 else ""
                )
                if ref:
                    if ref["inputs"] != record["inputs"]:
                        raise ValueError("Changed sector")
                    np.testing.assert_allclose(
                        t["result"]["signed"],
                        ref["result"]["signed"],
                        atol=2e-7,
                        rtol=0.0,
                    )
                save(dest, jsonable(dict(**record, **t)))
            print(
                case,
                t["result"]["priority"]["passes"],
                t["result"]["prediction"][68],
                flush=True,
            )
            todo.remove(case)
        if not todo or not wait:
            return
        if time.monotonic() > deadline:
            raise TimeoutError(todo)
        time.sleep(60)


if __name__ == "__main__":
    p0 = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "dense", "out"):
        p0.add_argument(k, type=Path)
    p0.add_argument("n", type=int, choices=(0, 34, 36))
    p0.add_argument("--wait", type=int, default=0)
    study(**vars(p0.parse_args()))
