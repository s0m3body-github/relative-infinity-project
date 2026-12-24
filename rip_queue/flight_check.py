"""Smooth the fully coherent 442-condition fit, leaving weights and strengths fixed."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import flight_smooth as ss
from .data import save, sha
from .g_return import jsonable


def spreads(mix):
    allowed = (0, 5, 6, 7)
    if any(i // ss.fs.STRIDE not in allowed for i, w in mix):
        raise ValueError("Lifetime in the coherent test")
    return sorted(i for i, w in mix if i >= ss.fs.STRIDE)


def study(nodes, source, extra, origin, conflict, cache, out):
    reference = json.loads(conflict.read_bytes())["coherent"]["all"]
    mix = reference["weights"]
    keys = spreads(mix)
    with np.load(cache, allow_pickle=False) as rec:
        if str(rec["origin"]) != sha(origin) or str(rec["code"]) != sha(ss.__file__):
            raise ValueError("Different numerical inputs")
        previous = list(rec["keys"])
        tags = list(rec["orders"])
        values = [rec[key] for key in ("angular", "other", "pairs")]
        known = {
            i: [v[previous.index(i)] for v in values] for i in keys if i in previous
        }
    rules, stats, corrections = ss.resample(
        nodes, source, extra, [i for i in keys if i not in known]
    )
    assert list(rules) == tags
    corrections.update(known)

    def predict(use, tag):
        fields = []
        for j, key in enumerate(("counts", "other", "spin_pairs")):
            delta = sum(
                w * corrections[k][j][tags.index(tag)] for k, w in mix if k in use
            )
            fields.append(reference["details"][key] + delta)
        return ss.fs.report(*fields)

    estimates = {tag: predict(keys, tag) for tag in tags}
    changes = {}
    for i in keys:
        d = predict([i], "uniform-1024")
        changes[str(i)] = dict(
            weight=dict(mix)[i],
            priority=d["priority"],
            controls=d["controls"],
            spin=d["spin_passes"],
            signed=d["signed"][:2, :, [63, 68, 96, 99]],
        )
    save(
        out,
        jsonable(
            dict(
                code=sha(__file__),
                origin=sha(origin),
                conflict=sha(conflict),
                stats=stats,
                results=estimates,
                one=changes,
            )
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("nodes", "source", "extra", "origin", "conflict", "cache", "out"):
        parser.add_argument(k, type=Path)
    study(**vars(parser.parse_args()))
