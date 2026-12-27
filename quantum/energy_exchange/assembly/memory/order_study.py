"""Exhaust the finite source family and separate the clock and memory controls."""
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import order as o

D = Path(__file__).parent
FILES = [*(D/f for f in ("__init__.py", "protocol.md", "order-plan.md", "order-push.json",
                         "loops.json", "test_order.py", "order.py")),
         f"rip_queue/studies/memory-order.json", f"rip_queue/recipes/memory-order-run.json",
         f"rip_queue/recipes/memory-order-score.json"]
MODES = ("normal", "blank", "flip", "mute", "one", "reverse", "arrival", "repeat",
         "switch", "independent")
PARTS = ["tests", *("size"+str(k) for k in range(5)), *MODES,
         *("delay"+str(i) for i in range(-8, 9))]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_order")
    if part.startswith("size"):
        return o.search(int(part[4:]))
    if part.startswith("delay"):
        r = [o.challenge("normal", int(part[5:]), i) for i in (None, 0, 1, 2, 3)]
        return dict(all=r[0], single=r[1:], flights=sum(x["flights"] for x in r), flags=[])
    return o.challenge(part)


def review(rows):
    optimum = [rows["size"+str(k)]["best"] for k in range(5)]
    flags = [] if optimum == [.5, 11/16, 7/8, 15/16, 1] else ["optimum"]
    for k, z in rows["size4"]["by_colour"].items():
        if (z["maximum"] == 1) != (k.count("1") == 2):
            flags.append(k)
    return dict(flags=flags, tests=rows["tests"]["tests"], optimum=optimum,
                flights=sum(r.get("flights", 0) for r in rows.values()),
                modes={m: [rows[m][k] for k in ("retained", "read", "first_changes",
                                                 "second_changes")] for m in MODES},
                delay={k[5:]: [z["all"]["read"], *[v["read"] for v in z["single"]]]
                       for k, z in rows.items() if k.startswith("delay")})


if __name__ == "__main__":
    run("memory-order", PARTS, FILES, evaluate, review)
