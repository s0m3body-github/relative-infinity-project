"""Preserve the complete search grid and both cutoffs."""
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import wait as w
from .arrival_study import FILES as EARLIER, HERE

FILES = [*EARLIER, *(HERE/name for name in ("wait.md", "wait-push.json", "wait.py", "test_wait.py",
                                           "arrival_study.py", "arrivals.json"))]
PARTS = ["tests", "control"]+[f"{kind}-{tag}-{source}-{cut}"
        for kind in ("local", "internal") for tag in w.CASES for source in (0, 1) for cut in (16, 32)]


def evaluate(part):
    if part in ("control", "tests"):
        return tests(__package__+(".test_wait" if part == "tests" else ".test_arrival"))
    kind, tag, source, cut = part.split("-")
    return w.trial(kind, tag, int(source), int(cut))


def review(rows):
    flags, comparison, budget = [], {}, {}
    residual = 0.
    for key in PARTS[2:]:
        if key.endswith("-32"):
            for p, q in zip(rows[key]["pairs"], rows[key[:-2]+"16"]["pairs"]):
                residual = max(residual, max(abs(x-y) for x, y in zip(p["series"], q["series"])))
    if residual >= 1e-6:
        flags.append("resolution")
    for tag in w.CASES:
        pairs = [(k, j, p) for k, r in rows.items() if r.get("variant") == tag and r["cutoff"] == 32
                 for j, p in enumerate(r["pairs"])]
        key, index, worst = max(pairs, key=lambda a: abs(a[2]["value"]))
        comparison[tag] = dict(trial=key, receiver=index, delay=worst["delay"], value=worst["value"],
                error=max(p["error"] for _, _, p in pairs), tail=max(p["tail"] for _, _, p in pairs),
                misses=sum(p["misses"] for _, _, p in pairs),
                affected=sum(p["misses"] > 0 for _, _, p in pairs),
                samples=sum(len(p["series"]) for _, _, p in pairs))
        if tag == "shared":
            for name in worst["costs"]:
                budget[name] = {field: [min(values), max(values)] for field in
                        ("necessary", "sufficient", "exposure", "duration", "envelope", "branch")
                        for values in [[p["costs"][name][field] for _, _, p in pairs]]}
    return dict(comparison=comparison, budget=budget, residual=residual, flags=flags)


if __name__ == "__main__":
    run("scale-wait", PARTS, FILES, evaluate, review)
