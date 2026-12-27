"""Recheck the fast control at the original time. Test a mobile pair law."""
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .loop_study import FILES as BASE, D
from . import motion as m
from . import loop

FILES = [*BASE, *(D/f for f in ("motion-plan.md", "motion-push.json", "motion.py",
                                "test_motion.py", "loops.json", "timing.json")),
         f"rip_queue/studies/memory-motion.json", f"rip_queue/recipes/memory-motion-run.json",
         f"rip_queue/recipes/memory-motion-score.json"]
GRID = [(48, 512), (48, 640), (72, 768), (72, 896), (96, 896), (96, 1024)]
PARTS = ["tests", *(f"{u}-{t}-{n}-{e}" for u in (0, 2)
                    for t, n, e in ([(t, n, 0) for t, n in GRID]
                                    + [(t, n, e) for t, n in GRID[::2][:2] for e in (1, 10, 100)]
                                    + [(72, n, "old") for n in (768, 896)]))]


def evaluate(part):
    if part == "tests":
        return dict(**tests(__package__+".test_motion"), rms2=m.free(9.))
    u, t, n, e = part.split("-")
    if e == "old":
        return m.swap.trial(int(n), int(t), .55, .075, -float(u), 1.)
    return m.trial(int(n), int(t), -float(u), int(e)/1000, n == "512" and e == "0")


def review(rows):
    results = {}
    for key in PARTS[1:]:
        data = rows[key]
        a, b = [data[k][-1] if key.endswith("old") else data[k] for k in ("even", "odd")]
        def score(mode, count):
            return loop.flow(a[mode], b[mode], count)["accuracy"]
        results[key] = dict(even=a["decoded"], odd=b["decoded"], raw=a["raw"], raw_odd=b["raw"],
                            early=score("decoded", 128), late=score("decoded", 1024),
                            bare=score("raw", 1024), seam=max(a["seam"], b["seam"]))
    return dict(flags=[], tests=rows["tests"]["tests"], readings=results,
                checks={k: max(x.get("checks", {}).get(k, 0.) for x in rows.values())
                        for k in ("even", "odd", "free", "support", "tail", "aligned", "dark", "reverse")})


if __name__ == "__main__":
    run("memory-motion", PARTS, FILES, evaluate, review)
