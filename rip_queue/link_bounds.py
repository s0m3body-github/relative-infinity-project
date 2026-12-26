"""Independent contrast stripes and one mandatory review."""
from pathlib import Path
from foundations.local_dynamics.entanglement.connectivity.choice.coalition import optimize
from synthesis.consolidation.world.relational.reflector.batch import run, tests

HERE = Path(optimize.__file__).parent
FILES = [*(HERE/f for f in ("bounds.py","optimize.py","test_coalition.py","protocol.md")),
         "rip_queue/recipes/link-bounds-run.json", "rip_queue/recipes/link-bounds-score.json",
         "rip_queue/studies/link-bounds.json"]
PARTS = ["tests", *[f"stripe-{i}" for i in range(len(optimize.AXIS))]]


def evaluate(part):
    if part == "tests":
        return tests(optimize.__package__+".test_coalition")
    b = optimize.AXIS[int(part.split("-")[1])]
    rows = [optimize.check(b,c) for c in optimize.AXIS]
    return dict(rows=rows, flags=[r for r in rows if not r["passed"]])


def review(groups):
    return optimize.summarize([r for part in PARTS[1:] for r in groups[part]["rows"]])


if __name__ == "__main__":
    run("link-bounds", PARTS, FILES, evaluate, review)
