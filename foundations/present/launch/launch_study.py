"""Cross the direction, recoil, drive stress, material law, profile and pitch."""
from itertools import product
from math import sqrt
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from ..stencil_study import FILES as ANCESTORS, evaluate as old_checks
from .push import Trial, simulate

D = Path(__file__).parent
FILES = [*ANCESTORS, D.parent/"stencil_study.py", D.parent/"stencil.json",
         *(D/f for f in ("__init__.py", "protocol.md", "push.json", "push.py", "radar.py",
                         "test_launch.py")),
         f"rip_queue/studies/present-launch.json", f"rip_queue/recipes/present-launch-run.json",
         f"rip_queue/recipes/present-launch-score.json"]
DRIVES = dict(long={}, rest=dict(energy=0), free=dict(g=0), weak=dict(energy=.05),
              strong=dict(energy=.4), short=dict(length=24), left=dict(mode="left"),
              balanced=dict(mode="balanced"), odd=dict(mode="odd"), linear=dict(mode="linear"),
              transparent=dict(g=1.), unreturned=dict(mode="one-way"))
BODIES = [(a, u) for a, u in product((.4, .3), (1., .9))]
N = (8, 16, 32)
CASES = {f"{drive}-{i}-{n}":Trial(n, a, u, **params)
         for n in N for drive, params in DRIVES.items() for i, (a, u) in enumerate(BODIES)}
PARTS = ["tests", *CASES]


def evaluate(part):
    if part == "tests":
        prior = old_checks("tests")
        new = tests(__package__+".test_launch")
        return dict(tests=prior["tests"]+new["tests"], flags=prior["flags"]+new["flags"])
    row = simulate(CASES[part])
    flags = [] if row["early"] and row["late"] else ["no single radar track"]
    return dict(**row, flags=flags)


def compare(row, control, when):
    r, rest, u = row[when], control[when], row["case"]["u"]
    if not r or not rest or abs(r["v"]) >= u:
        return None
    v = r["v"]
    f = sqrt(1-(v/u)**2)
    light = sqrt(1-v*v)
    z = dict(v=v, factor=f, rate=r["rate"]/rest["rate"], width=r["width"]/rest["width"],
             spread=r["spread"])
    for key in ("rate", "width"):
        z[key+"_error"] = z[key]/f-1
        z[key+"_light_error"] = z[key]/light-1
    return z


def review(rows):
    flags, table = [], {}
    for key, c in CASES.items():
        name, i, n = key.split("-")
        base = rows[f"rest-{i}-{n}"]
        r = rows[key]
        early, late = (compare(r, base, window) for window in ("early", "late"))
        table[key] = dict(early=early, late=late)
        if c.n != max(N):
            continue
        if not late:
            flags.append([key, "track"])
            continue
        if name == "long" and c.a == .4:
            for field, ok in [("speed", late["v"] > .05), ("rate", abs(late["rate_error"]) < .005),
                              ("width", abs(late["width_error"]) < .02),
                              ("balance", max(map(abs, r["drift"].values())) < .005)]:
                if not ok:
                    flags.append([key, field])
        if name in ("rest", "unreturned", "balanced", "odd", "free") and abs(late["v"]) > 1e-6:
            flags.append([key, "symmetry"])
        if name == "left" and late["v"] >= 0:
            flags.append([key, "mirror"])
        if name == "unreturned" and abs(r["drift"]["P"]) < .01:
            flags.append([key, "momentum control"])
    return dict(tests=rows["tests"]["tests"], readings=table, flags=flags)


if __name__ == "__main__":
    run("present-launch", PARTS, FILES, evaluate, review)
