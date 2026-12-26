"""Evaluate motion and clock windows without setting a source history."""
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .cavity_study import HERE, FILES as EARLIER
from . import recoil as r

FILES = [*EARLIER, *(HERE/f for f in ("cavity_study.py", "zeros.json", "recoil.py", "test_recoil.py"))]
PARTS = ["tests", "control"]+[f"{kind}-{tag}-{held}-{mode}-{n}" for kind in ("local", "internal")
        for tag in r.c.VARIANTS for held in (0, 1) for mode in r.MODES for n in r.PITCH]


def evaluate(part):
    if part in ("control", "tests"):
        return tests(__package__+(".test_recoil" if part == "tests" else ".test_cavity"))
    kind, variant, held, mode, n = part.split("-")
    return r.trial(kind, variant, int(held), mode, int(n))


def review(rows):
    flags, comparison = [], {}
    differences = {}
    for mode in r.MODES:
        fine = [k for k in PARTS if k.endswith(f"-{mode}-32")]
        trials = [rows[k] for k in fine]
        peaks = {key: [min(t[key] for t in trials), max(t[key] for t in trials)] for key in
                 ("fraction", "exterior", "interior", "leak", "closure", "defect", "sine_error")}
        if mode == "prepared":
            peaks["wave"] = max(t["wave_error"] for t in trials)
        if mode == "kick":
            peaks["precursor"] = max(t["precursor"] for t in trials)
        comparison[mode] = peaks
        for variant in r.c.VARIANTS:
            def readings(k, n):
                row = rows[k.rsplit("-", 1)[0]+"-"+str(n)]
                return np.array([a[name] for w in row["windows"] for a in w["readings"]
                                 for name in ("beat", "mean", "inward")])
            changes = [max(np.max(abs(readings(k, n)-readings(k, n*2)))
                           for k in fine if rows[k]["variant"] == variant) for n in (8, 16)]
            differences[mode+"-"+variant] = changes
    return dict(comparison=comparison, changes=differences, flags=flags)


if __name__ == "__main__":
    run("scale-recoil", PARTS, FILES, evaluate, review)
