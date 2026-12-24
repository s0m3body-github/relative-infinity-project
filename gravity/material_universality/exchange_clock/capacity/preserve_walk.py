"""Intersect the archived walk grid with reference successes, without a new fit."""
from itertools import combinations
import json

import numpy as np

from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from .readout_priority import HERE
from .joint_tags import GRID, SPIN, t


def evaluate(rows, readings, mode, limit, factor):
    # Reversal conventions are alternatives for one histogram.
    eligible = [r for r in readings if r["group"] == mode or "/" not in r["group"]]
    if len(eligible) != 76:
        raise ValueError("Check walk labels")
    controls = [r for r in eligible if r[limit] in ("reference_only", "both_pass")]
    centre, = [r for r in eligible if r["label"] == "4B/0"]

    def predictions(r):
        panel, site = r["label"].split("/")
        if panel == "4B":
            return [z["returns"][mode][int(site)+6] for z in rows]
        return [z["panels"][panel][int(site)+3] for z in rows]

    values = np.array([predictions(r) for r in controls])
    returns = np.array(predictions(centre))
    residual = values - np.array([r["observed"] for r in controls])[:, None]
    keep = abs(residual) <= factor * np.array([r["width"] for r in controls])[:, None]
    recovered = abs(returns-centre["observed"]) <= factor * centre["width"]
    labels = [r["label"] for r in controls]
    held = [i for i, r in enumerate(controls) if not r["training"]]
    ok = keep.all(axis=0)
    clean = ok & recovered
    counts = keep.sum(axis=0)
    best = int(counts[recovered].max()) if recovered.any() else None
    witnesses = []
    # Smallest subsets of controls incompatible with a recovered centre on the grid.
    if recovered.any() and not clean.any():
        for size in (1, 2, 3):
            witnesses = [[labels[i] for i in ix] for ix in combinations(range(len(controls)), size)
                         if not np.any(recovered & keep[list(ix)].all(axis=0))]
            if witnesses:
                break
    return dict(controls=labels, held=len(held), kept=int(ok.sum()),
                held_kept=int(keep[held].all(axis=0).sum()),
                return_range=[float(returns[ok].min()), float(returns[ok].max())] if ok.any() else None,
                recovered=int(recovered.sum()), both=int(clean.sum()),
                held_and_recovered=int((keep[held].all(axis=0) & recovered).sum()),
                best_retained_with_return=best,
                smallest_conflicts_through_three=witnesses,
                recovered_with_each={k: int((recovered & y).sum()) for k, y in zip(labels, keep)})


def main():
    study = json.loads((HERE / "data/precision-and-return.json").read_text())["capacity-joint-tags"]["report"]
    readings = json.loads((HERE / "data/readout-priority.json").read_text())["report"]["all"]["rows"]
    packets, hashes = parents("capacity-joint-tags")
    if len(packets) != len(GRID) or hashes != study["inputs"]:
        raise ValueError("Changed inputs")
    rows = []
    for params, files in packets:
        site, angle = GRID[int(params["block"])]
        for p, r in zip(SPIN, files["tags.json"]["rows"], strict=True):
            if (r["ps"], r["bias"], r["pc"]) != (site/1000, angle/1000, p):
                raise ValueError("Changed grid")
            rows.append(r)
    if len(rows) != study["count"]:
        raise ValueError("Incomplete grid")
    report = {key: {k: evaluate(rows, readings, k, key, width) for k in t.INVERSE}
              for key, width in (("two", 2), ("one", 1))}
    evidence("preserve", dict(count=len(rows), parents=len(hashes), results=report))
    verdict("diagnostic")


if __name__ == "__main__":
    main()
