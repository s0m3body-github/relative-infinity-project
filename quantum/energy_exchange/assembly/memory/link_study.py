"""An ordinary walk, full spin change of basis and the additive two-body alternative."""
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .write_study import A, D, SIZES, FILES as BASE
from . import link as l

FILES = [*BASE, A/"walk.py", A/"walks.json", *(D/f for f in ("write_study.py", "link-plan.md",
         "link-push.json", "writes.json", "link.py", "test_link.py")),
         f"rip_queue/studies/memory-link.json", f"rip_queue/recipes/memory-link-run.json",
         f"rip_queue/recipes/memory-link-score.json"]
KINDS = ("both", "cross", "triple", "full")
KEYS = [f"{s}-{a}" for s in SIZES for a in (40, 55)]
PARTS = ["tests", "probes", *(f"walk-{i}" for i in range(1, 5)), *(k+"-"+d for k in KEYS for d in KINDS)]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_link")
    if part == "probes":
        return l.probes()
    if part.startswith("walk"):
        return l.walk_test(int(part[-1]))
    s, a, d = part.split("-")
    t, n = SIZES[s]
    return l.trial(n, t, int(a)/100, d, s == "main" and a == "55")


def review(rows):
    results, original, dark = {}, 0., 0.
    for key in KEYS:
        for kind in KINDS:
            r = rows[key+"-"+kind]
            a, b = [r[s][-1] for s in ("even", "odd")]
            x, y = a["decoded"], b["decoded"]
            z, w = x["flip"], y["flip"]
            if kind == "full":
                original = max(original, z, w)
            if kind == "triple":
                dark = max(dark, w)
            results[key+"-"+kind] = dict(even=z, odd=w, contrast=z-w,
                                         distance=.5*np.hypot(x["real"]-y["real"], x["imag"]-y["imag"]),
                                         plain=a["plain_count"], minus=a["minus_count"],
                                         pair=a["minus"]["total"], raw=a["raw"]["flip"])
    return dict(flags=["control"] if max(original, dark) > 1e-18 else [],
                tests=rows["tests"]["tests"], original=original, dark=dark, comparison=results,
                walk=max(rows[f"walk-{i}"]["error"] for i in range(1, 5)),
                checks={k: max(x.get("checks", {}).get(k, 0.) for x in rows.values())
                        for k in ("tail", "invariant", "exchange", "reverse", "fringe")})


if __name__ == "__main__":
    run("memory-link", PARTS, FILES, evaluate, review)
