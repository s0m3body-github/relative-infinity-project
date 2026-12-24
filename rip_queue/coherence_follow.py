"""Forecast the expanded-library witnesses on all remaining complete waves."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import time
import numpy as np
from . import coherence_predict as q
from .data import save, sha
from .g_return import jsonable

schedule = q.schedule


def record(t):
    if set(t["cases"]) != {"cell", "mixed"}:
        raise ValueError("Both fits are required")
    specs = []
    mix = {}
    for k, item in t["cases"].items():
        if (
            item["stage"] != "both"
            or len(item["signed"]) != 974
            or max(abs(np.asarray(item["signed"]))) > 1.0
        ):
            raise ValueError("Incomplete fit")
        q.validate(item["specs"], item["mix"])
        mix[k] = [(len(specs) + i, w) for i, w in item["mix"]]
        specs.extend(item["specs"])
    return dict(specs=specs, mix=mix)


def study(folder, verified, out, n, wait):
    info = json.loads(verified.read_bytes())
    rec = record(info)
    out.mkdir(exist_ok=True, parents=True)
    todo = schedule(n)
    deadline = time.monotonic() + wait
    while todo:
        for case in todo.copy():
            i, k, e = case
            files = q.paths(folder, *case)
            if not all(path.is_file() for path in files):
                continue
            base = dict(
                code=sha(__file__),
                verified=sha(verified),
                detector=sha(q.p.__file__),
                inputs=[sha(f) for f in files],
            )
            dest = out / f"{i}-{k}-{e}.json"
            if dest.exists():
                t = json.loads(dest.read_bytes())
                if any(t[a] != v for a, v in base.items()):
                    raise ValueError("Changed inputs")
            else:
                t = q.p.point(folder, *case, rec)
                for key, v in t["results"].items():
                    ref = info["cases"][key]["fresh"].get(
                        f"{i}-{e}" if k == "base" else f"{i}-{k}" if e == 54.4 else ""
                    )
                    if ref:
                        if ref["inputs"] != base["inputs"]:
                            raise ValueError("Changed sector")
                        np.testing.assert_allclose(
                            v["signed"], ref["result"]["signed"], atol=2.0e-7, rtol=0.0
                        )
                save(dest, jsonable(dict(**base, **t)))
            print(
                case,
                {
                    key: (
                        v["priority"]["passes"],
                        v["prediction"][68],
                        v["prediction"][96],
                        v["prediction"][105],
                    )
                    for key, v in t["results"].items()
                },
                flush=True,
            )
            todo.remove(case)
        if not todo or not wait:
            return
        if time.monotonic() > deadline:
            raise TimeoutError(todo)
        time.sleep(60)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "verified", "out"):
        parser.add_argument(k, type=Path)
    parser.add_argument("n", type=int, choices=(0, 34, 36))
    parser.add_argument("--wait", type=int, default=0)
    study(**vars(parser.parse_args()))
