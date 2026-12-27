"""Compare repeatability with cumulative survival and transfer to a different pulse."""
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import survival as s

D = Path(__file__).parent
FILES = [*(D/f for f in ("__init__.py", "protocol.md", "plan-push.json", "survival-plan.md",
         "phase-push.json", "survival.py", "test_survival.py")),
         f"rip_queue/studies/assembly-survival.json", f"rip_queue/recipes/assembly-survival-run.json",
         f"rip_queue/recipes/assembly-survival-score.json"]
KEYS = [f"{u}-{t}" for u in (1, 2, 4, 8) for t in (25, 50, 100, 200)]
PARTS = ["tests", *("a"+k for k in KEYS), *("r"+k for k in KEYS)]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_survival")
    u, t = map(int, part[1:].split("-"))
    return s.series(-u if part[0] == "a" else u, t/100)


def review(rows):
    results, mirror = {}, 0.
    for key in KEYS:
        x = rows["a"+key]["selected"]
        y = rows["r"+key]["selected"]
        mirror = max(mirror, max(abs(x[m][k]-y[m][k]) for m in x for k in ("through", "next", "switch")))
        results[key] = dict(start=x["0"]["next"], repeat=x["16"]["next"],
                            fraction=x["16"]["through"], change=x["16"]["switch"]-x["0"]["switch"],
                            tail_ratio=x["100000"]["tail_ratio"], grid=x["100000"]["grid"])
    return dict(flags=["sign"] if mirror > 1e-9 else [], tests=rows["tests"]["tests"],
                mirror=mirror, changes=results,
                checks={k: max(x.get("checks", {}).get(k, 0.) for x in rows.values())
                        for k in rows["a1-25"]["checks"]})


if __name__ == "__main__":
    run("assembly-survival", PARTS, FILES, evaluate, review)
