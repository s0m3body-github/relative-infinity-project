"""Cross the field speed, motion, rest profile, grid and on-board probe."""
from itertools import product
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from simulator.present.field import evolve, weak

D = Path(__file__).parent
FILES = [*(D/f for f in ("__init__.py", "protocol.md", "plan-push.json", "field-plan.md",
                         "field-push.json", "test_field.py")),
         "simulator/present/__init__.py", "simulator/present/field.py",
         f"rip_queue/studies/present-field.json", f"rip_queue/recipes/present-field-run.json",
         f"rip_queue/recipes/present-field-score.json"]
N = (8, 16, 32, 64)
U = (1., .9)
CASES = list(product(U, (.3, .4), (0., -.6, .6, -.8, .8)))
PARTS = ["tests", *("pulse"+str(i) for i in range(len(CASES)*len(N))),
         *("wave"+str(i) for i in range(8))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_field")
    if part.startswith("wave"):
        i = int(part[4:])
        r = weak(N[i%4], U[i//4])
        return dict(**r, flags=[] if r["error"] < 1e-10 else ["dispersion"])
    i = int(part[5:])
    u, a, v = CASES[i//4]
    r = evolve(N[i%4], v, u, a)
    return dict(**r, flags=[] if r["turn"] < r["arrival"] <= 24 else ["ray"])


def review(rows):
    table, flags = [], []
    for i, (u, a, v) in enumerate(CASES):
        if not v:
            continue
        def series(j):
            return [rows["pulse"+str(j*4+k)] for k in range(4)]
        moving, rest = series(i), series(i-i%5)
        ratios = [r["round"]/s["round"] for r, s in zip(moving, rest)]
        misses = [key for key in ("rate", "width", "slope", "round")
                  if any(abs(l["errors"][key]) <= abs(r["errors"][key])
                         for l, r in zip(moving, moving[1:]))]
        exact = moving[-1]["reference"]["round"]
        if u == 1 and misses:
            flags.append([i, "refinement", misses])
        if u < 1 and not all((z-1)/(exact-1) > .5 for z in (ratios[-1], moving[-1]["round"])):
            flags.append([i, "optical"])
        table.append(dict(series=i, u=u, a=a, speed=v, exact=exact,
                          finest=moving[-1]["errors"], measured=ratios,
                          grid=[s["probe"]["wrapped_error"] for s in moving], misses=misses))
    return dict(tests=rows["tests"]["tests"], series=table, flags=flags,
                weak_error=max(r["error"] for k, r in rows.items() if k.startswith("wave")))


if __name__ == "__main__":
    run("present-field", PARTS, FILES, evaluate, review)
