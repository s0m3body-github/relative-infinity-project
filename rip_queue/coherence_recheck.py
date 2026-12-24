"""Replay the strongest constraint set reached by each predeclared search."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import coherence_compare as c
from . import coherence_extended as ext
from . import coherence_pool as pool
from .data import save, sha
from .g_return import jsonable


def rescale(spec, r):
    return [
        (i, l, rate, scale, x, c.inside(z, r), "pair" if z is not None else r)
        for i, l, rate, scale, x, z, _ in spec
    ]


def best(tests):
    return next(
        (k for k in reversed(c.d.cs.MODES) if "weights" in tests.get(k, {})), None
    )


def expand(source, weights):
    spec, mix = [], []
    for code, w in weights:
        r, i = pool.unpack(code)
        events, prob = c.d.expand(source, [(i, 1.0)], "pair")
        mix.extend([(len(spec) + j, v * w) for j, v in prob])
        spec.extend(rescale(events, float(r)))
    return spec, mix


def study(source, extra, beam, full, score, out, labels):
    ref = json.loads(score.read_bytes())
    info = dict(code=sha(__file__), dense=sha(c.__file__), score=sha(score), cases={})
    for label in labels:
        if ":" in label:
            if ref["code"] != sha(pool.__file__):
                raise ValueError("Wrong pool")
            key, panel = label.split(":")
            tests = ref["cases"][key][panel]
            add = panel == "expanded"
        else:
            if ref["code"] != sha(ext.__file__):
                raise ValueError("Wrong library")
            tests = ref["cases"][label]
            add = True
        stage = best(tests)
        if stage is None:
            continue
        t = tests[stage]
        spec, mix = (expand if ":" in label else c.expand)(source, t["weights"])
        v = c.replay(extra, beam, full, spec, mix)
        z = v["signed"]
        np.testing.assert_allclose(z, t["transfer"], rtol=0.0, atol=2.0e-7)
        pick = c.ci.select(stage, add)[1]
        if max(abs(z[pick])) > 1:
            raise ArithmeticError("Lost measurement")
        v.update(
            replay=max(abs(z - t["transfer"])),
            stage=stage,
            weights=t["weights"],
            specs=spec,
            mix=mix,
        )
        info["cases"][label] = v
        print(label, stage, v["replay"], v["defect"], flush=True)
        save(out, jsonable(info))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("source", "extra", "beam", "full", "score", "out"):
        p.add_argument(k, type=Path)
    p.add_argument("labels", nargs="+")
    study(**vars(p.parse_args()))
