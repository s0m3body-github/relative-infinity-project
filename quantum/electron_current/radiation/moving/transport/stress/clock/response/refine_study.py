"""Follow the failed regulator controls and the change of sign with distance."""
import json
from . import receiver, refinement as r
from .study import FILES, HERE, run, tests

SCALES = ("scale20", "scale35", "scale80")
FINE = {"small": (256, .25), "large": (512, .25)}
PARTS = ["tests", "derivative"] + [f"{k}-{g}" for k in SCALES for g in FINE] + [
    f"held-{l}-{p}" for l in (1280, 2560) for p in (1, .5)]
SOURCES = FILES+[HERE/f for f in ("results.json", "study.py", "refinement.py", "refinement.md",
                                  "refinement-push.json", "test_refinement.py")]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_refinement")
    if part == "derivative":
        return r.regulator()
    if part.startswith("held-"):
        _, length, pitch = part.split("-")
        return r.localized(int(length), float(pitch))
    key, grid = part.split("-")
    receiver.GRIDS[grid] = FINE[grid]
    return receiver.run(key, grid)


def review(rows):
    first = json.loads(r.FIRST.read_bytes())
    flags, comparison, errors = [], {}, []
    modes = ("stationary", "sudden", "dressed")
    if first["audit"]["flags"] != [k+"-"+s for k in SCALES for s in modes]:
        raise ValueError("lost pitch failures")
    for k in SCALES:
        implicit = {(z["length"], z["pitch"]): z["fixed"]
                    for z in rows["derivative"]["series"][k]}
        for g, dims in {**receiver.GRIDS, **FINE}.items():
            data = rows if g in FINE else first["results"]
            d = data[k+"-"+g]["ratios"]["stationary"][-1]
            errors.append(abs(d-implicit[dims]))
        estimates = {}
        for mode in modes:
            current = rows[k+"-large"]["ratios"][mode][-1]
            length = abs(rows[k+"-small"]["ratios"][mode][-1]/current-1)
            pitch = abs(first["results"][k+"-long2"]["ratios"][mode][-1]/current-1)
            if abs(current-1) >= .01 or max(length, pitch) >= .005:
                flags.append(k+"-"+mode)
            estimates[mode] = dict(value=current, pitch=pitch, length=length)
        comparison[k] = estimates
    if max(errors) >= 1e-5:
        flags.append("pole derivative")
    held = [z for name, z in rows.items() if name.startswith("held-")]
    spread = max(max(s)-min(s) for s in zip(*[[t["distance"] for t in z["matches"]] for z in held]))
    error = max(abs(t["read"]/t["static"]-1)
                for z in held for pair in z["observations"] for t in pair)
    return dict(flags=flags, implicit_error=max(errors), comparisons=comparison,
                crossing_spread=spread, projected_error=error, previous=first["audit"]["flags"])


if __name__ == "__main__":
    run("bound-refine", PARTS, SOURCES, evaluate, review)
