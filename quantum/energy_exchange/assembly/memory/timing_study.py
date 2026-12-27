"""Travel, reverse, and count both coarse timing and independent drift."""
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import timing as t

D = Path(__file__).parent
FILES = [*(D/f for f in ("__init__.py", "order.py", "order-plan.md", "order.json",
                         "timing-plan.md", "timing-push.json", "test_timing.py", "timing.py")),
         f"rip_queue/studies/memory-timing.json", f"rip_queue/recipes/memory-timing-run.json",
         f"rip_queue/recipes/memory-timing-score.json"]
PARTS = ["tests", "counts", "back", *(k+str(i) for k in "ab" for i in range(-8, 9))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_timing")
    if part in ("counts", "back"):
        f = 1 if part == "counts" else -1
        data = {k: t.count(f, **kw) for k, kw in (
            ("both", {}), ("a", dict(port=1)), ("b", dict(port=-1)),
            ("one", dict(shifts=(0,))), ("broken", dict(broken=True)),
            ("iid", dict(independent=True)), ("suppress", dict(suppressed=True)))}
        for s in t.SHIFTS:
            data["omit"+str(s)] = t.count(f, shifts=tuple(x for x in t.SHIFTS if x != s))
        return dict(series=data, flags=[])
    return t.cross(1 if part[0] == "a" else -1, int(part[1:]))


def review(rows):
    flags = []
    out = {}
    for prefix, k in zip("ab", ("counts", "back")):
        series = rows[k]["series"]
        fixed = {i: [rows[prefix+str(i)][q] for q in ("stored", "read")] for i in range(-8, 9)}
        if any(fixed[i] != [1, 1] for i in t.RANGE):
            flags.append(prefix)
        if any(z["read"] == 1 for key, z in series.items() if key != "both"):
            flags.append(k)
        out[prefix] = dict(fixed=fixed, scores={x: [z["stored"], z["read"]]
                                              for x, z in series.items()})
    return dict(flags=flags, tests=rows["tests"]["tests"], tracks=out,
                flights=sum(r.get("flights", 0) for r in rows.values()))


if __name__ == "__main__":
    run("memory-timing", PARTS, FILES, evaluate, review)
