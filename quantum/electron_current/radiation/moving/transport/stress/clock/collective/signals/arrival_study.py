"""Audit of local clock records and independently computed switch work."""
from pathlib import Path
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import arrival as a
from .odd_study import CORE

HERE = Path(__file__).parent
FILES = [*CORE, *(HERE/n for n in ("odd_study.py", "response.json", "arrival.py",
                                    "test_arrival.py", "test_odd.py"))]
PARTS = ["tests", "control", "blank"]+[f"{kind}-{tag}-{tau}-{j}-{k}"
        for kind in ("local", "internal") for tag in a.MODELS for tau in a.RISES
        for j in (0, 1) for k in a.ORDERS]


def evaluate(part):
    if part in ("tests", "control"):
        return tests(__package__+(".test_arrival" if part == "tests" else ".test_odd"))
    if part == "blank":
        records = {name: a.measure(.31, .12, .14, name) for name in ("active", "blocked", "identity")}
        records["opposite"] = a.measure(-.31, .12, .14)
        records["repeat"] = a.measure(.31, .12, .14)
        flags = []
        if records["active"] != records["repeat"] or records["active"]["bit"][0] != records["opposite"]["bit"][0]:
            flags.append("memory")
        for key in ("blocked", "identity"):
            if np.ptp(records[key]["bit"]) > 1e-12:
                flags.append("inactive")
        return dict(records=records, flags=flags)
    kind, tag, tau, held, order = part.split("-")
    return a.trial(kind, tag, int(tau), int(held), int(order))


def review(rows):
    flags, comparison = [], {}
    resolution = work = phase = 0.
    for variant in a.MODELS:
        comparison[variant] = {}
        for tau in a.RISES:
            trials = [r for r in rows.values() if r.get("variant") == variant and r["tau"] == tau and
                      r["order"] == max(a.ORDERS)]
            for r in trials:
                smaller = rows[f'{r["kind"]}-{variant}-{tau}-{r["held"]}-{min(a.ORDERS)}']
                for label in r["windows"]:
                    for p, q in zip(r["windows"][label]["pairs"], smaller["windows"][label]["pairs"]):
                        resolution = max(resolution, abs(p["beat"][0]-q["beat"][0]))
                        phase = max(phase, max(abs(t-p["exact"]) for t in p["beat"]))
                work = max(work, max(abs(w["excess"]-w["spectral"]) for w in r["work"]))
            errors = [p["error"] for r in trials for label in ("late", "later") for p in r["windows"][label]["pairs"]]
            bounds = [x for r in trials for x in r["envelope"]]
            comparison[variant][tau] = dict(maximum=max(errors), misses=sum(e >= .01 for e in errors),
                    bound=max(bounds), unresolved=sum(e >= .01 for e in bounds), samples=len(errors),
                    stationary=max(abs(x-1) for r in trials for x in r["target"]),
                    excess=max(r["support"]["excess"] for r in trials))
    if resolution >= 1e-5:
        flags.append("resolution")
    return dict(comparison=comparison, quadrature=resolution, phase=phase, work=work, flags=flags)


if __name__ == "__main__":
    run("scale-arrival", PARTS, FILES, evaluate, review)
