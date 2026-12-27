"""Audit the parity argument and deliberately change the triple interaction."""
from .phase_study import D, FILES as BASE
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import node as b

FILES = [*BASE, *(D/f for f in ("phase_study.py", "phases.json", "node-plan.md",
         "node-push.json", "node.py", "test_node.py")),
         f"rip_queue/studies/assembly-node.json", f"rip_queue/recipes/assembly-node-run.json",
         f"rip_queue/recipes/assembly-node-score.json"]
CHANGES = ("plain", "triple", "up", "down")
SIZES = dict(short=(32, 512), main=(48, 512), large=(48, 640), long=(64, 768), far=(96, 1024))
KEYS = [f"{s}-{a}" for s in SIZES for a in (40, 55)]
PARTS = ["tests", "waves", *(k+"-"+d for k in KEYS for d in CHANGES)]


def evaluate(part):
    if part == "tests":
        return tests(__package__+".test_node")
    if part == "waves":
        waves = {f"{a}:{u}": b.defect(a, u) for a in (.27, .4, .55, .65) for u in (-3, -2, 1, 4)}
        return dict(waves=waves, flags=[k for k, w in waves.items() if
                    max(w["elsewhere"], w["odd"]) > 1e-10 or min(w["triple"], w["adjacent"]) < 1e-6])
    size, angle, change = part.split("-")
    t, n = SIZES[size]
    return b.test_packet(n, int(angle)/100, t, change)


def review(rows):
    results, delta = {}, 0.
    for key in KEYS:
        trials = {d: rows[key+"-"+d]["series"] for d in CHANGES}
        results[key] = {d: {k: {"late": r[2]["separated"], "last": r[3]["separated"],
                                "contact": r[3]["contact"], "flux": r[3]["outward"]}
                            for k, r in x.items()} for d, x in trials.items()}
        for a, b in zip(trials["plain"]["odd"], trials["triple"]["odd"], strict=True):
            delta = max(delta, max(abs(a[k]-b[k]) for k in a))
    return dict(flags=["node"] if delta > 1e-10 else [], tests=rows["tests"]["tests"],
                insensitive=delta, comparisons=results,
                checks={k: max(x.get("checks", {}).get(k, 0.) for x in rows.values())
                        for k in sorted({k for x in rows.values() for k in x.get("checks", {})})})


if __name__ == "__main__":
    run("assembly-node", PARTS, FILES, evaluate, review)
