"""Cross-check the two independently completed energies and save signed changes."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from . import geometry_watch as watch
from . import geometry_drift as drift
from .data import save, sha
from .g_return import jsonable


def check(local, remote):
    if (
        local["inputs"] != remote["inputs"]
        or len(local["inputs"]) != 113
        or not local["rates"].items() <= remote["rates"].items()
    ):
        raise ValueError("Mismatched sectors or strengths")
    a = local["results"]["extent"]
    b = remote["results"]["holdout-extent"]
    if a["priority"]["passes"] != b["priority"]["passes"]:
        raise ValueError("Changed score")
    np.testing.assert_allclose(a["signed"], b["signed"], rtol=0.0, atol=2e-7)
    return abs(np.array(a["counts"]) - b["counts"]).max()


def study(beam, source, holdout, live, out):
    r = json.loads(holdout.read_bytes())
    result = dict(
        code=sha(__file__), holdout=sha(holdout), watch=sha(watch.__file__), points={}
    )
    for n in (34, 36):
        for e in (54.3944, 54.3943):
            key = f"{n}-{e}"
            path = live / f"{key}.json"
            remote = json.loads(path.read_bytes())
            if remote["fits"]["geometry_watch.py"] != sha(watch.__file__) or remote[
                "fits"
            ]["holdout"] != sha(holdout):
                raise ValueError("Changed frozen distribution")
            local = watch.probe.point(beam, source, n, e, r)
            mismatch = check(local, remote)
            r["points"][key] = local
            result["points"][key] = dict(remote=sha(path), difference=mismatch, **local)
            print(
                key,
                mismatch,
                local["results"]["extent"]["priority"]["passes"],
                flush=True,
            )
    with TemporaryDirectory(dir=out.parent) as temp:
        joined = Path(temp) / "joined.json"
        records = Path(temp) / "drift.json"
        save(joined, jsonable(r))
        drift.study(beam, source, joined, records)
        result["allocation"] = json.loads(records.read_bytes())
        del result["allocation"]["holdout"]
    save(out, jsonable(result))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("beam", "source", "holdout", "live", "out"):
        p.add_argument(k, type=Path)
    study(**vars(p.parse_args()))
