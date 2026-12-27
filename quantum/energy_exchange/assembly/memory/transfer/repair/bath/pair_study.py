"""Audit whether the register can return intact while entangling two free carriers."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .motion_study import FILES as BASE, D
from . import pair as p

FILES = [*BASE, *(D/f for f in ("motion_study.py", "motion.json", "pair-plan.md",
                                 "pair-push.json", "test_pair.py", "pair.py")),
         f"rip_queue/studies/bath-pair.json", f"rip_queue/recipes/bath-pair-run.json",
         f"rip_queue/recipes/bath-pair-score.json"]
SPEEDS = [F(i, 4) for i in range(-4, 5)]
KEYS = list(combinations_with_replacement(SPEEDS, 2))
PARTS = ["tests", *("pair"+str(i) for i in range(len(KEYS)))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_pair")
    return p.integrate(*KEYS[int(part[4:])])


def review(rows):
    ordered = [rows["pair"+str(i)] for i in range(len(KEYS))]
    ranks = [F(r["entangled"]) for r in ordered]
    return dict(tests=rows["tests"]["tests"], flags=[], maximum=str(max(ranks)),
                maximum_cases=[i for i, t in enumerate(ranks) if t == max(ranks)],
                cells=sum(v["cells"] for v in ordered),
                forgotten=max(v["forgotten"] for v in ordered),
                error=max(v["error"] for v in ordered),
                masses=[[r["v"], r["w"], r["entangled"]] for r in ordered])


if __name__ == "__main__":
    run("bath-pair", PARTS, FILES, evaluate, review)
