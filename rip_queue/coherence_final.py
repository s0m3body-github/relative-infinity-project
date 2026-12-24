"""Reconstruct the two-target search with both enlarged atoms present."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import coherence_orbitals as o
from . import coherence_recheck as r
from .data import save, sha
from .g_return import jsonable


def stack(v):
    new = np.array(v["fresh"]["34-p1"]["result"]["signed"])[o.ci.PICK]
    return np.r_[v["signed"], new]


def study(source, extra, beam, full, score, out):
    info = json.loads(score.read_bytes())
    if info["code"] != sha(o.__file__) or set(info["cases"]) != {"cell", "mixed"}:
        raise ValueError("Incomplete search")
    report = dict(
        code=sha(__file__), dense=sha(r.c.__file__), score=sha(score), cases={}
    )
    for key, tests in info["cases"].items():
        stage = r.best(tests)
        if not stage:
            continue
        t = tests[stage]
        spec, mix = r.c.expand(source, t["weights"])
        v = r.c.replay(extra, beam, full, spec, mix)
        if v["fresh"]["34-p1"]["inputs"] != info["waves"]:
            raise ValueError("Wrong atom")
        z = stack(v)
        np.testing.assert_allclose(z, t["transfer"], atol=2.0e-7, rtol=0.0)
        j = o.select(stage)[1]
        if max(abs(z[j])) > 1:
            raise ArithmeticError("Lost measurement")
        v.update(
            signed=z,
            stage=stage,
            replay=max(abs(z - t["transfer"])),
            weights=t["weights"],
            specs=spec,
            mix=mix,
        )
        report["cases"][key] = v
        print(key, stage, v["replay"], v["defect"], flush=True)
        save(out, jsonable(report))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("source", "extra", "beam", "full", "score", "out"):
        parser.add_argument(k, type=Path)
    study(**vars(parser.parse_args()))
