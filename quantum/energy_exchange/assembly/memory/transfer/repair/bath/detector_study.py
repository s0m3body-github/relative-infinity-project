"""Direct launch integration, positive and negative perturbations and readout controls."""
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .pair_study import FILES as BASE, D
from . import detector as d

FILES = [*BASE, *(D/f for f in ("pair_study.py", "pair.json", "detector-plan.md",
                                 "detector-push.json", "test_detector.py", "detector.py")),
         f"rip_queue/studies/bath-detector.json", f"rip_queue/recipes/bath-detector-run.json",
         f"rip_queue/recipes/bath-detector-score.json"]
ANGLES = (-.05, -.02, -.01, -.005, -.001, .001, .005, .01, .02, .05)
CASES = [(i, u, v) for i in d.SPEEDS
         for u, v in [(0., 0.), *((a, 0.) for a in ANGLES), *((0., a) for a in ANGLES)]]
PARTS = ["tests", *("prep"+str(i) for i in d.SPEEDS), *("case"+str(i) for i in range(len(CASES)))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_detector")
    if part.startswith("prep"):
        return d.preparation(int(part[4:]))
    return d.integrate(*CASES[int(part[4:])])


def review(rows):
    results = [rows["case"+str(i)] for i in range(len(CASES))]
    data = {str(k): [[r["phase"], r["turn"], r["raw"]["total"], r["calibrated"]["total"],
                      r["return_all"], r["return_zero"], r["negativity"]]
                     for r in results if r["key"] == k] for k in d.SPEEDS}
    for key, table in data.items():
        assert abs(table[0][2]-rows["prep"+key]["grid"]["1.0"]) < 1e-10
    return dict(flags=[], tests=rows["tests"]["tests"], error=max(r["error"] for r in results),
                table=data)


if __name__ == "__main__":
    run("bath-detector", PARTS, FILES, evaluate, review)
