"""Separate independent hopping, fitted hopping and the printed theory."""
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import walk as w

D = Path(__file__).parent
FILES = [*(D/f for f in ("__init__.py", "protocol.md", "plan-push.json", "prepare.sh",
         "figure-input.txt", "test_walk.py", "walk.py")),
         f"rip_queue/studies/assembly-walk.json", f"rip_queue/recipes/assembly-walk-run.json",
         f"rip_queue/recipes/assembly-walk-score.json"]
PARTS = ["tests", *(f"{i}-{k}" for i in range(1, 5) for k in ("read", "main", "fit", "free",
         "scan0", "scan1", "scan2", "scan3", "scan4")), "4-gradient"]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_walk")
    i, kind = part.split("-")
    return w.trial(int(i)-1, kind)


def review(rows):
    panels = {}
    for i in "1234":
        obs = rows[i+"-read"]["measured"]
        first, fit, free = [rows[i+"-"+kind]["cases"][0] for kind in ("main", "fit", "free")]
        grid = [x for k in range(5) for x in rows[f"{i}-scan{k}"]["cases"]]
        bounds = [min(x["double"] for x in grid), max(x["double"] for x in grid)]
        panels[i] = dict(reading=[obs[k] for k in ("lower", "midpoint", "upper")],
                         independent=first["double"], grid=bounds,
                         residual=[bounds[0]-obs["upper"], bounds[1]-obs["lower"]],
                         fit=fit["double"], free=free["double"],
                         center=[obs["center"], first["central"], fit["central"]],
                         fit_to_print=fit["reference"], norm=obs["total"])
    cases = [x for r in rows.values() for x in r.get("cases", [])]
    return dict(flags=[], tests=rows["tests"]["tests"], panels=panels,
                checks={k: max(x.get(k, 0.) for x in cases) for k in ("norm", "fock", "size", "size_max")})


if __name__ == "__main__":
    run("assembly-walk", PARTS, FILES, evaluate, review)
