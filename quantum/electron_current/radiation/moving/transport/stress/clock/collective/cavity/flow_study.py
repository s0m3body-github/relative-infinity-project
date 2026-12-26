"""Audit amplitude dependence, energy placement and the fixed support."""
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .cavity_study import HERE, FILES as EARLIER
from . import flow

FILES = [*EARLIER, *(HERE/f for f in ("cavity_study.py", "zeros.json", "motion.json", "flow.py",
                                      "flow.md", "flow-push.json", "test_flow.py"))]
PARTS = ["tests", "control"]+[f"{kind}-{tag}-{held}-{a}-{n}" for kind in ("local", "internal")
        for tag in flow.c.VARIANTS for held in (0, 1) for a in (8, 12) for n in flow.c.ORDERS]


def evaluate(part):
    if part in ("control", "tests"):
        return tests(__package__+(".test_flow" if part == "tests" else ".test_cavity"))
    kind, tag, held, a, n = part.split("-")
    return flow.trial(kind, tag, int(held), int(a), int(n))


def review(rows):
    residual, flags, comparison = 0., [], {}
    for a in (8, 12):
        trials = []
        for key in PARTS[2:]:
            if key.endswith(f"-{a}-96"):
                r, small = rows[key], rows[key[:-2]+"48"]
                residual = max(residual, max(abs(r[f]-small[f]) for f in ("total", "spring", "norm", "speed", "spread")))
                trials.append(r)
        comparison[a] = dict(speed=max(r["speed"] for r in trials), material=max(r["trials"][-1]["speed"] for r in trials),
            spread=[min(t["spread"] for t in trials), max(t["spread"] for t in trials)],
            inertia=max(t["total"]/t["bare"] for t in trials),
            excess=min(t["trials"][0]["residual"] for t in trials),
            balance=max(z["drift"] for t in trials for z in t["trials"]),
            joint=max(z["joint"] for t in trials for z in t["trials"]))
    if residual > 1e-10:
        flags.append("resolution")
    return dict(comparison=comparison, residual=residual, flags=flags)


if __name__ == "__main__":
    run("scale-flow", PARTS, FILES, evaluate, review)
