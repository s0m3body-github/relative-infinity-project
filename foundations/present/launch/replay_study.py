"""Separate identical-sample checks from each renewed flight and fit."""
import json
import sys
from math import pi
from synthesis.consolidation.world.relational.reflector.batch import run
from .shape_study import D, FILES as SHAPE
from .replay import capture, repeat

FILES = [*SHAPE, *(D/f for f in ("shape_study.py", "shape.json", "replay-plan.md",
                                  "long-push.json", "replay.py")),
         "rip_queue/recipes/present-angle-capture.json",
         f"rip_queue/studies/present-angle.json", f"rip_queue/recipes/present-angle-run.json",
         f"rip_queue/recipes/present-angle-score.json"]
KEYS = set(json.loads((D/"shape.json").read_text())["flags"])-{"review"}
ROTATIONS = ["rotate"+str(j) for j in range(24)]
PARTS = [*KEYS, *ROTATIONS]


def evaluate(part):
    if part in KEYS:
        return capture(part)
    from rip_queue.parallel_reductions import parents
    packets, inputs = parents("present-angle-capture")
    samples = {params["part"]:files["reading.json"] for params, files in packets}
    if samples.keys() != KEYS or any(v["parameters"]["part"] != k for k, v in samples.items()):
        raise ValueError("incomplete replay")
    result = {k:repeat(z["row"], 2*pi*int(part[6:])/24) for k, z in samples.items()}
    ok = all(r["error"] < 1e-10 and r["rotation"] < 1e-10 and r["kind"] != "other"
             for r in result.values())
    return dict(records=result, inputs=inputs, flags=[] if ok else ["comparison"])


def review(rows):
    if rows.keys() != set(ROTATIONS):
        raise ValueError("missing treatment")
    groups, flags = {}, []
    for k in sorted(KEYS):
        variants = [z["records"][k] for z in rows.values()]
        kinds = sorted({v["kind"] for v in variants})
        if kinds != ["old", "revised"] or len({v["input"] for v in variants}) != 1:
            flags.append(k)
        groups[k] = dict(kinds=kinds, samples=variants[0]["samples"],
                         error=max(v["error"] for v in variants),
                         shift=max(v["rotation"] for v in variants))
    return dict(cases=groups, hits=len(groups)-len(flags), samples=sum(z["samples"] for z in groups.values()),
                worst=max(z["error"] for z in groups.values()), shift=max(z["shift"] for z in groups.values()),
                flags=flags)


if __name__ == "__main__":
    run("present-angle", PARTS if len(sys.argv)>1 else ROTATIONS, FILES, evaluate, review)
