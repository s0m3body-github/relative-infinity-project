"""Keep every encounter, closed-channel control, sign mirror and recurrence check."""
from pathlib import Path
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import collision as c

D = Path(__file__).parent
FILES = [*(D/f for f in ("__init__.py", "protocol.md", "plan-push.json", "collision-plan.md",
         "collision-push.json", "test_collision.py", "collision.py")),
         f"rip_queue/studies/assembly-collision.json", f"rip_queue/recipes/assembly-collision-run.json",
         f"rip_queue/recipes/assembly-collision-score.json"]
U = (1, 2, 3, 4, 5, 6, 8)
KEYS = [f"{d}-{u}" for d in (2, 3) for u in U]
PARTS = ["tests", *("pair-"+k for k in KEYS), *(m+"-"+k for k in KEYS
         for m in ("hit", "short", "miss", "away", "mirror", "large")),
         "zero-2-0", "zero-3-0", "wide-2-2", "wide-3-2"]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_collision")
    mode, d, u = part.split("-")
    d, u = int(d), int(u)
    if mode == "pair":
        cases = [c.two(n, 48, s*u, np.pi/d) for n in (384, 512) for s in (-1, 1)]
        return dict(cases=cases, flags=["pair"] if any(x["drift"] > 1e-10 for x in cases) else [])
    a = {"short": 36, "wide": 72}.get(mode, 48)
    n = {"large": 512, "wide": 640}.get(mode, 384)
    return c.run(n, a, u if mode == "mirror" else -u, d, mode if mode in ("miss", "away") else "hit",
                 u == 2 and mode in ("hit", "mirror", "wide"))


def review(rows):
    flags, comparison, symmetry = [], {}, 0.
    for k in KEYS:
        x = rows["hit-"+k]["trace"]
        y = rows["mirror-"+k]["trace"]
        for a, b in zip(x, y, strict=True):
            for name in ("energy", "projected", "contact", "separated", "outward", "third_energy"):
                sign = -1 if "energy" in name else 1
                symmetry = max(symmetry, abs(a[name]-sign*b[name]))
        ends = {m: rows[m+"-"+k]["trace"][-1]["separated"]
                for m in ("hit", "short", "large", "miss", "away")}
        z = x[-1]
        comparison[k] = dict(initial=x[0]["projected"], late=x[-2]["separated"], last=ends,
                             change_size=abs(ends["large"]-ends["hit"]),
                             projection=z["projected"], overlap=z["overlap"],
                             remote=z["remote_contact"], outward=z["outward"],
                             spectator=z["third_energy"]/z["projected"] if z["projected"] else None,
                             seam=max(t["seam"] for t in x))
    if symmetry > 5e-10:
        flags.append("sign")
    return dict(flags=flags, tests=rows["tests"]["tests"], symmetry=symmetry, comparison=comparison,
                two_drift=max(r["drift"] for k in KEYS for r in rows["pair-"+k]["cases"]),
                max_checks={key: max(t.get("checks", {}).get(key, 0.) for t in rows.values())
                            for key in ("drift", "invariant", "tail", "reverse")})


if __name__ == "__main__":
    run("assembly-collision", PARTS, FILES, evaluate, review)
