"""Calibrated spin exchange, with no tag measurement during either crossing."""
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .write_study import D, FILES as BASE
from . import swap as s

FILES = [*BASE, *(D/f for f in ("write_study.py", "links.json", "swap-plan.md", "swap-push.json",
         "test_swap.py", "swap.py")),
         f"rip_queue/studies/memory-swap.json", f"rip_queue/recipes/memory-swap-run.json",
         f"rip_queue/recipes/memory-swap-score.json"]
SIZES = dict(main=(48, 384), large=(48, 512), long=(72, 512), far=(96, 768))
KEYS = [f"{k}-{a}-{w}-{u}" for k in SIZES for a in (40, 55) for w in (45, 75, 120) for u in (0, 2)]
PARTS = ["tests", *KEYS, *(f"{k}-55-75-{u}" for k in ("off", "weak", "mobile", "fast") for u in (0, 2))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_swap")
    size, angle, width, u = part.split("-")
    t, n = SIZES.get(size, SIZES["long"])
    motion = {"weak": .01, "mobile": .1, "fast": 1.}.get(size, 0.)
    return s.trial(n, t, int(angle)/100, int(width)/1000, -float(u), motion,
                   offset=36 if size == "off" else 0,
                   reverse=angle == "55" and width == "75" and size in ("main", "mobile"))


def review(rows):
    results = {}
    for key in PARTS[1:]:
        r = rows[key]
        a, b = [r[s][-1] for s in ("even", "odd")]
        results[key] = dict(even=a["decoded"], odd=b["decoded"], raw=a["raw"], raw_odd=b["raw"],
                            aligned=a["aligned_pair"], changed=a["visitor_pair"],
                            late=r["even"][0]["decoded"], seam=max(a["seam"], b["seam"]),
                            change=r["prep"]["change"])
    return dict(flags=[], tests=rows["tests"]["tests"], comparison=results,
                checks={k: max(x.get("checks", {}).get(k, 0.) for x in rows.values())
                        for k in ("invariant", "support", "tail", "fringe", "dark", "exchange", "reverse")})


if __name__ == "__main__":
    run("memory-swap", PARTS, FILES, evaluate, review)
