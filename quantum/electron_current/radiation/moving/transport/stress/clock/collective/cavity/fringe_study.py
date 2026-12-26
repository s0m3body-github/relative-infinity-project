"""Audit field, time, momentum and analyzer effects separately."""
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .recoil_study import HERE, FILES as EARLIER
from . import fringe as f

FILES = [*EARLIER, *(HERE/p for p in ("recoil_study.py", "motion.json", "fringe.py",
            "test_fringe.py", "detector.md", "detector-push.json", "../../dressing/readings.json",
            "../signals/test_arrival.py", "../signals/arrival.py"))]
PARTS = ["tests", "control"]+[f"{kind}-{tag}-{i}-{grid}" for kind in ("local", "internal")
        for tag in ("control", *(f"{v}-{j}-{mode}" for v in ("free", "shared")
                    for j in (0, 1) for mode in ("kick", "prepared")))
        for i in range(3) for grid in f.GRIDS]


def evaluate(part):
    if part in ("control", "tests"):
        name = __package__+".test_fringe" if part == "tests" else __package__.rsplit(".", 1)[0]+".signals.test_arrival"
        return tests(name)
    kind, *tag, i, grid = part.split("-")
    variant, held, mode = ("free", 0, "control") if tag == ["control"] else tag
    return f.trial(kind, variant, int(held), mode, int(i), grid)


def review(rows):
    comparison, flags, controls = {}, [], {}
    for variant in ("free", "shared"):
        keys = [k for k, r in rows.items() if r.get("variant") == variant and r["grid"] == "fine"]
        fields = [entry for key in keys for entry in rows[key]["fields"]]
        comparison[variant] = {k: max(t[k] or 0. for t in fields)
                               for k in ("matched", "ordinary", "transferred", "analytic", "time", "parent")}
        for grid in ("medium", "wide"):
            def values(k):
                return np.array([a for t in rows[k]["fields"] for a in t["results"]["8"]["values"].values()])
            comparison[variant][grid] = max(np.max(abs(values(k)-values(k[:-4]+grid))) for k in keys)
        for label in ("ordinary", "transferred"):
            comparison[variant][label+"_case"] = max(keys, key=lambda k: max(e[label] for e in rows[k]["fields"]))
    for label in ("multiplier", "ordinary", "matched", "transferred"):
        controls[label] = max(r[label] for r in rows.values() if r.get("mode") == "control")
    if min(max(c[k] for c in comparison.values()) for k in ("ordinary", "transferred")) <= 1e-5:
        flags.append("missing-contrast")
    return dict(comparison=comparison, controls=controls,
                derivative=max(p["derivative"] for r in rows.values() for p in r.get("poles", [])), flags=flags)


if __name__ == "__main__":
    run("scale-fringe", PARTS, FILES, evaluate, review)
