"""Publish dense detector forecasts for completed energies without refitting."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import time
from . import geometry_probe as probe
from .data import save, sha
from .g_return import jsonable

gd = probe.gd
KEYS = ("holdout", "minimal", "verify", "replay")


def merge(records):
    specs = []
    mix = {}
    for key, r in records.items():
        for k, t in r["mix"].items():
            mix[key + "-" + k] = [[len(specs) + i, w] for i, w in t]
        specs.extend(r["specs"])
    return dict(specs=specs, mix=mix)


def study(folder, source, records, n, out, wait):
    out.mkdir(exist_ok=True, parents=True)
    inputs = {k: records / f"{k}.json" for k in KEYS}
    hashes = {k: sha(p) for k, p in inputs.items()}
    for p in (
        Path(__file__),
        Path(probe.__file__),
        Path(gd.__file__),
        Path(probe.gt.__file__),
        Path(gd.fa.__file__),
    ):
        hashes[p.name] = sha(p)
    rows = {k: json.loads(p.read_bytes()) for k, p in inputs.items()}
    if any(
        t["code"] != sha(probe.gt.__file__) or t["audit"] != sha(gd.fa.__file__)
        for t in rows.values()
    ):
        raise ValueError("Detector changed")
    fit = merge(rows)
    todo = list(gd.gb.ENERGIES)
    deadline = time.monotonic() + wait
    while todo:
        for e in todo.copy():
            paths = [gd.expected(folder, n, e, j) for j in range(113)]
            if not all(p.is_file() for p in paths):
                continue
            path = out / f"{n}-{e}.json"
            if path.exists():
                t = json.loads(path.read_bytes())
                if t["fits"] != hashes or t["inputs"] != {
                    str(j): sha(p) for j, p in enumerate(paths)
                }:
                    raise ValueError("Changed source")
            else:
                t = probe.point(folder, source, n, e, fit)
                save(path, jsonable(dict(fits=hashes, **t)))
            todo.remove(e)
            print(
                n,
                e,
                {k: v["priority"]["passes"] for k, v in t["results"].items()},
                flush=True,
            )
        if not todo or not wait:
            return
        if time.monotonic() > deadline:
            raise TimeoutError(todo)
        time.sleep(90)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "source", "records"):
        p.add_argument(k, type=Path)
    p.add_argument("n", type=int, choices=(34, 36))
    p.add_argument("out", type=Path)
    p.add_argument("--wait", type=int, default=0)
    study(**vars(p.parse_args()))
