"""Frozen intermediate durations and a separate floating point trace."""
import json
from math import pi
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .duration_study import D, FILES as DURATION, evaluate as old_checks
from .phase import scatter, forecast
from .trace import fingerprint, summarize
from .turn import sweep, solution

FILES = [*DURATION, *(D/f for f in ("duration_study.py", "duration.json", "turn-plan.md",
                                    "turn-push.json", "test_turn.py", "turn.py", "trace.py")),
         f"rip_queue/studies/present-turn.json", f"rip_queue/recipes/present-turn-run.json",
         f"rip_queue/recipes/present-turn-score.json"]
LENGTHS = [72, 144, 192, *range(232, 289, 8), 304, 320, 352, 384, 416, 480]
FINE = (232, 248, 264, 288)
PARTS = ["tests", *("trace"+str(i) for i in range(16, 48)),
         *(f"force-{d}" for d in LENGTHS), *(f"run-{d}-{n}" for d in LENGTHS for n in (8, 16)),
         *(f"run-{d}-32" for d in FINE)]


def evaluate(part):
    if part == "tests":
        first, extra = old_checks("tests"), tests(__package__+".test_turn")
        return dict(tests=first["tests"]+extra["tests"], flags=first["flags"]+extra["flags"])
    if part.startswith("trace"):
        return fingerprint(int(part[5:]))
    name, *numbers = part.split("-")
    d = int(numbers[0])
    if name == "force":
        r, t = scatter(np.array([pi/4]), .4, 1., 3., 32)
        coef, reflect = float(-2*(r.conj()*t).imag[0]), float(abs(r[0])**2)
        values = [[solution(d, coef, reflect, drag, n) for drag in (False, True)] for n in (4, 8)]
        err = max(abs(a-b) for a, b in zip(*values))
        return dict(static=.2*forecast(.4, 1., 3., d, 32)["kick"], moving=values[1][0],
                    drag=values[1][1], error=err, flags=[] if err < 1e-6 else ["time step"])
    z = sweep(d, int(numbers[1]))
    return dict(**z, flags=[] if z["velocity"] is not None else ["missing clock"])


def review(rows):
    readings, flags = [], []
    for d in LENGTHS:
        ref = rows[f"run-{d}-16"]
        readings.append(dict(length=d, p=ref["kick"], v=ref["velocity"],
                             coarse=rows[f"run-{d}-8"]["kick"],
                             fine=rows[f"run-{d}-32"]["kick"] if d in FINE else None,
                             **{k:v for k, v in rows[f"force-{d}"].items() if k != "flags"}))
    errors = {key:sum(abs(r["p"]-r[key]) for r in readings)/len(readings)
              for key in ("static", "moving", "drag")}
    misses = {key:[r["length"] for r in readings if r["p"]*r[key] <= 0] for key in errors}
    if not min(errors["moving"], errors["drag"]) < errors["static"]:
        flags.append("motion")
    if not any(r["p"] > 0 for r in readings if 224 < r["length"] < 448):
        flags.append("turn")
    originals = [json.loads((D/(s+".json")).read_text())["results"]["long-0-8"][k]
                 for s, k in [("launch", "packet_hash"), ("shape", "replay")]]
    return dict(tests=rows["tests"]["tests"], readings=readings, errors=errors,
                misses=misses, trace=summarize(rows, originals), flags=flags)


if __name__ == "__main__":
    run("present-turn", PARTS, FILES, evaluate, review)
