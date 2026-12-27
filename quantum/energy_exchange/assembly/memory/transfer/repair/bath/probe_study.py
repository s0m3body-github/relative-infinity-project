"""A moving carrier challenged by dephasing, rotations and a finite readout."""
from fractions import Fraction as F
from math import pi
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .motion_study import FILES as BASE, D
from . import probe as p

FILES = [*BASE, *(D/f for f in ("motion_study.py", "motion.json", "pair-plan.md",
                                 "pair-push.json", "test_probe.py", "probe.py")),
         f"rip_queue/studies/bath-probe.json", f"rip_queue/recipes/bath-probe-run.json",
         f"rip_queue/recipes/bath-probe-score.json"]
SPEEDS = [F(-1), F(0), F(1, 4), F(1, 3), F(1, 2), F(1)]
VARIANTS = [(0., 0.), (0., -pi), *[(a, 0.) for a in (.01, .05, .2, pi/2)],
            *[(0., a) for a in (.01, .05, .2, pi/2)]]
PARTS = ["tests", *("scan"+str(i) for i in range(len(VARIANTS)*len(SPEEDS)))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_probe")
    i, j = divmod(int(part[4:]), len(VARIANTS))
    return p.interval(SPEEDS[i], *VARIANTS[j], copies=j == 0)


def review(rows):
    by_speed = {}
    for i, v in enumerate(SPEEDS):
        group = [rows["scan"+str(i*len(VARIANTS)+j)] for j in range(len(VARIANTS))]
        assert abs(group[1]["plus"][0]-1.) < 1e-10
        by_speed[str(v)] = dict(scores=[r["plus"] for r in group],
                                lowest_copy=min((r[0], k+1)
                                                for k, r in enumerate(group[0]["copies"][1])))
    return dict(flags=[], tests=rows["tests"]["tests"], variants=VARIANTS, comparison=by_speed,
                error=max(v.get("error", 0.) for v in rows.values()))


if __name__ == "__main__":
    run("bath-probe", PARTS, FILES, evaluate, review)
