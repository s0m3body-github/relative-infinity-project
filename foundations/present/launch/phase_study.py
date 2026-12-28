"""An external scattering calculation predicts recoil from a relative phase."""
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from pathlib import Path
D = Path(__file__).parent
from .push import Trial
from .phase import collide, forecast

FILES = [*(D/f for f in ("__init__.py", "protocol.md", "phase-plan.md", "follow-push.json",
                         "phase.py", "test_phase.py", "radar.py", "push.py", "shape.py",
                         "launch.json")),
         "simulator/present/field.py", "simulator/present/__init__.py",
         f"rip_queue/studies/present-phase.json", f"rip_queue/recipes/present-phase-run.json",
         f"rip_queue/recipes/present-phase-score.json"]
CASES = [(3., 1., 56), (1., 1., 56), (5., 1., 56), (10., 1., 56),
         (0., 1., 56), (3., 1., 24), (3., .9, 56)]
ENERGY = [1/256, 1/64, .2]
GROUPS = ["plus", "minus", "even", "odd", "distinct"]
PARTS = ["tests"]
for i in range(len(CASES)):
    for n in (16, 32):
        PARTS.append(f"static-{i}-{n}")
        for j in range(len(ENERGY)):
            variants = GROUPS if i == 0 or (n == 16 and j == 0) else GROUPS[:2]
            PARTS.extend(f"{group}-{i}-{n}-{j}" for group in variants)


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_phase")
    group, i, n, *index = part.split("-")
    g, u, length = CASES[int(i)]
    if group == "static":
        row = forecast(.4, u, g, length, int(n))
        ok = max(row["flux"], row["quadrature"], abs(row["norm"]-1)) < 1e-8
        return dict(**row, flags=[] if ok else ["flux"])
    c = Trial(int(n), u=u, g=g, length=length, energy=ENERGY[int(index[0])])
    row = collide(c, group)
    flags = []
    if abs(row["start_P"]) > 1e-10:
        flags.append("initial imbalance")
    if group in GROUPS[2:] and abs(row["kick"]) >= 1e-8:
        flags.append("symmetry")
    return dict(**row, flags=flags)


def review(rows):
    results, flags = [], []
    for i, (g, u, d) in enumerate(CASES):
        target = rows[f"static-{i}-32"]["kick"]
        worst = max(abs(rows[f"plus-{i}-{n}-{j}"]["kick"]+rows[f"minus-{i}-{n}-{j}"]["kick"])
                    for n in (16, 32) for j in range(3))
        if worst > 1e-8:
            flags.append([i, "mirror"])
        results.append(dict(g=g, u=u, length=d, target=target, symmetry=worst,
                            static_shift=target-rows[f"static-{i}-16"]["kick"],
                            grid=[[rows[f"plus-{i}-{n}-{j}"]["kick"] for j in range(3)]
                                  for n in (16, 32)]))
    x = rows["plus-0-32-0"]["kick"]
    if abs(x) < .1 or abs(x-results[0]["target"]) > .05:
        flags.append("phase prediction")
    if rows["minus-0-32-0"]["kick"]*x >= 0 or abs(rows["distinct-0-32-0"]["kick"]) >= 1e-8:
        flags.append("pair")
    return dict(tests=rows["tests"]["tests"], results=results, flags=flags)


if __name__ == "__main__":
    run("present-phase", PARTS, FILES, evaluate, review)
