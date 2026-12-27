"""Keep inverse diagnosis of the theory row separate from experiment."""
from .walk_study import D, FILES as BASE
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import print_check as p

FILES = [*BASE, *(D/f for f in ("walk_study.py", "walks.json", "filter-plan.md",
         "filter-push.json", "test_print.py", "print_check.py")),
         f"rip_queue/studies/assembly-print.json", f"rip_queue/recipes/assembly-print-run.json",
         f"rip_queue/recipes/assembly-print-score.json"]
MODES = ("printed", "ratio", "duration", "rounded", "inverse", "alternative")
PARTS = ["tests", *(f"{i}-{mode}" for i in range(1, 5) for mode in MODES)]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_print")
    i, mode = part.split("-")
    x = p.inverse(int(i)-1, mode, p.printed(int(i)-1))
    return dict(result=x, flags=["optimizer"] if x.get("status", 1) <= 0 else [])


def review(rows):
    panels = {i: {m: rows[f"{i}-{m}"]["result"]["held_bins"] for m in MODES} for i in "1234"}
    return dict(flags=[], tests=rows["tests"]["tests"], held=panels)


if __name__ == "__main__":
    run("assembly-print", PARTS, FILES, evaluate, review)
